#!/usr/bin/env python3
"""
LeadForge Verify — multi-stage verification pipeline for a docking lead.

Stages
  1. Docking input      LeadForge score vs reference drug (supplied, not recomputed)
  2. Structure/binding  Boltz-2 (free HF Space attempt) + generated Boltz-2/Chai-1 inputs
  3. ADMET              RDKit descriptors, Lipinski/Veber, PAINS/Brenk, QED, ESOL, BOILED-Egg approx
  4. CellGemma          google/cellgemma HF Space attempt (ZeroGPU quota may block)
  5. MedGemma           free-route check (gated model; blocked honestly without access)
  6. Virtual patient    one-compartment PK + Emax PD simulation, assumptions listed

HONESTY RULES (built in, not optional):
  - Prediction is triage, not proof. Only a lab assay decides.
  - Blocked stages say "blocked" with the exact reason. No invented numbers.
  - Virtual patient is a simulation, not a real patient. No cure claims.
  - AlphaFold 3 weights are restricted (non-commercial, access by request);
    this pipeline uses Boltz-2 (MIT) / Chai-1 instead.

Usage:
  ~/workspace/.venv-fc/bin/python verify.py \
      --lead-id CHEMBL5288495 \
      --lead-smiles 'CCc1ccc...' \
      --target 'SGLT2 (SLC5A2)' --uniprot P31639 \
      --reference-name dapagliflozin \
      --reference-smiles 'CCOC1=...' \
      --lead-dock -7.03 --reference-dock -4.84 \
      --sequence-file sglt2.fasta --dose-mg 10
"""
import argparse, json, math, os, sys, urllib.request, urllib.error
from datetime import date
from pathlib import Path

HEADER = (
    "> **Prediction is triage, not proof. Only a lab assay decides.**\n"
    "> Virtual patient below is a computer simulation, not a real patient.\n"
    "> No cure claims. Blocked stages are marked blocked — no number is invented.\n"
)

# ---------------------------------------------------------------- stage 3 ADMET
def admet(smiles: str) -> dict:
    from rdkit import Chem
    from rdkit.Chem import Descriptors, Crippen, Lipinski, QED, rdMolDescriptors
    from rdkit.Chem.FilterCatalog import FilterCatalog, FilterCatalogParams

    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return {"status": "blocked", "reason": f"RDKit could not parse SMILES: {smiles}"}
    mw = Descriptors.MolWt(mol)
    logp = Crippen.MolLogP(mol)
    tpsa = rdMolDescriptors.CalcTPSA(mol)
    hbd, hba = Lipinski.NumHDonors(mol), Lipinski.NumHAcceptors(mol)
    rot = Lipinski.NumRotatableBonds(mol)
    arom = Lipinski.NumAromaticRings(mol)
    frac_csp3 = Lipinski.FractionCSP3(mol)
    # ESOL solubility (Delaney 2004): logS = 0.16 -0.63*logP -0.0062*MW +0.066*rot -0.74*arom
    logs = 0.16 - 0.63 * logp - 0.0062 * mw + 0.066 * rot - 0.74 * arom
    alerts = {}
    for name in ("PAINS", "BRENK"):
        p = FilterCatalogParams()
        p.AddCatalog(getattr(FilterCatalogParams.FilterCatalogs, name))
        cat = FilterCatalog(p)
        alerts[name] = [e.GetDescription() for e in cat.GetMatches(mol)]
    lipinski_viol = sum([mw > 500, logp > 5, hbd > 5, hba > 10])
    veber_ok = tpsa <= 140 and rot <= 10
    # BOILED-Egg approximation (Daina & Zoete): GI high if TPSA<=131.6 and logP<=5.88 (WLOGP approx by Crippen logP)
    gi_high = tpsa <= 131.6 and logp <= 5.88
    bbb = tpsa < 79 and 0.4 < logp < 6.0  # rough yolk region
    return {
        "status": "done", "method": "RDKit (local, deterministic)",
        "mw": round(mw, 2), "logp_crippen": round(logp, 2), "tpsa": round(tpsa, 2),
        "hbd": hbd, "hba": hba, "rotatable_bonds": rot, "aromatic_rings": arom,
        "fraction_csp3": round(frac_csp3, 3), "qed": round(QED.qed(mol), 3),
        "esol_logs_mol_l": round(logs, 2),
        "esol_class": ("highly soluble" if logs > 0 else "soluble" if logs > -2 else
                       "moderately soluble" if logs > -4 else "poorly soluble" if logs > -6 else "insoluble"),
        "lipinski_violations": lipinski_viol, "veber_ok": veber_ok,
        "pains_alerts": alerts["PAINS"], "brenk_alerts": alerts["BRENK"],
        "gi_absorption_high_boiled_egg_approx": gi_high,
        "bbb_permeant_approx": bbb,
        "not_computed": "CYP inhibition, hERG, Ames, clearance — need Vecura/SwissADME/pkCSM web run or lab data; not guessed here.",
    }

# ---------------------------------------------------------------- stage 2 Boltz
def stage_boltz(sequence, lead_smiles, ref_smiles, outdir: Path, try_api: bool) -> dict:
    """Generate runnable Boltz-2/Chai-1 inputs; optionally attempt the free HF Space."""
    result = {"status": "blocked", "alphafold3_note":
              "AlphaFold 3 weights are restricted (non-commercial, by request) — not used. "
              "Boltz-2 is MIT-licensed; Chai-1 web is free with sign-in."}
    if not sequence:
        result["reason"] = "No target sequence supplied (--sequence-file). Inputs not generated."
        return result
    outdir.mkdir(parents=True, exist_ok=True)
    for label, smi in (("lead", lead_smiles), ("reference", ref_smiles)):
        if not smi:
            continue
        (outdir / f"boltz2_{label}.yaml").write_text(
            "version: 1\nsequences:\n  - protein:\n      id: A\n"
            f"      sequence: {sequence}\n      msa: empty\n"
            "  - ligand:\n      id: B\n"
            f"      smiles: '{smi}'\n"
            "properties:\n  - affinity:\n      binder: B\n")
        (outdir / f"chai1_{label}.fasta").write_text(
            f">protein|name=target\n{sequence}\n>ligand|name={label}\n{smi}\n")
    result["inputs_generated"] = sorted(p.name for p in outdir.iterdir())
    result["free_routes"] = [
        "Browser (no login, ~3 runs/day): https://huggingface.co/spaces/Corollary-Labs/boltz-2-online",
        "Colab T4 (Google sign-in): pip install boltz; boltz predict boltz2_lead.yaml --use_msa_server",
        "Chai-1 web (email sign-in, structure only, no affinity): https://lab.chaidiscovery.com/",
    ]
    if try_api:
        # Corollary Space rejects non-browser curl (403, verified 2026-12-23). Record, don't spoof.
        try:
            req = urllib.request.Request(
                "https://corollary-labs-boltz-2-online.hf.space/gradio_api/queue/join",
                data=json.dumps({"data": [sequence, lead_smiles]}).encode(),
                headers={"Content-Type": "application/json"})
            with urllib.request.urlopen(req, timeout=30) as r:
                result["api_attempt"] = f"HTTP {r.status} — queued; poll Space for affinity_pred_value"
                result["status"] = "submitted-unconfirmed"
        except Exception as e:  # noqa: BLE001 - record honestly
            result["api_attempt"] = f"failed: {type(e).__name__}: {e}"
            result["reason"] = ("Free Boltz-2 Space not reachable from this VM (browser-only / daily limit). "
                                "Inputs generated; run via browser or Colab route above.")
    else:
        result["reason"] = "API attempt skipped (--no-api). Inputs generated for browser/Colab route."
    return result

# ---------------------------------------------------------------- stage 4 CellGemma
def stage_cellgemma(lead_id, lead_smiles, try_api: bool) -> dict:
    result = {"model": "google/cellgemma-e4b (Apache 2.0)",
              "route": "https://huggingface.co/spaces/google/cellgemma (signed-in browser) or Colab T4 notebook"}
    if not try_api:
        result.update(status="blocked", reason="API attempt skipped (--no-api).")
        return result
    payload = {"dataset": "tahoe", "cell_idx": 0, "kind": "drug", "drug_name": lead_id,
               "smiles": lead_smiles, "concentration_um": 1.0, "gene": "",
               "max_new_tokens": 180, "temperature": 0}
    try:
        req = urllib.request.Request(
            "https://google-cellgemma.hf.space/gradio_api/queue/join",
            data=json.dumps({"data": [json.dumps(payload)]}).encode(),
            headers={"Content-Type": "application/json"})
        with urllib.request.urlopen(req, timeout=30) as r:
            body = r.read().decode()[:300]
        result.update(status="submitted-unconfirmed", api_response=body,
                      note="Queued only — result must be polled; not claimed as a prediction.")
    except Exception as e:  # noqa: BLE001
        result.update(status="blocked",
                      reason=(f"HF Space API failed from VM: {type(e).__name__}: {e}. "
                              "Known state 2026-12-22: unauthenticated ZeroGPU quota exceeded; "
                              "signed-in browser run works (A549 Panobinostat proof). "
                              "Local run impossible: ~15.6 GB bf16 vs VM RAM."))
    result["limit"] = ("Cell lines in Tahoe/K562 sets are cancer lines; for a kidney target like SGLT2 "
                       "this is at best a stress/off-target signal, not efficacy. Triage only.")
    return result

# ---------------------------------------------------------------- stage 5 MedGemma
def stage_medgemma(lead_id, target, admet_lead, outdir: Path) -> dict:
    prompt = (
        f"You are a clinical pharmacology reviewer. Lead {lead_id} is a computational hit against {target}. "
        f"RDKit ADMET: {json.dumps(admet_lead)}. List: (1) likely class side effects of {target} inhibition, "
        "(2) patient groups at higher risk, (3) drug-interaction classes to check, "
        "(4) what lab data would be needed before any human use. State uncertainty. No dosing recommendation.")
    outdir.mkdir(parents=True, exist_ok=True)
    (outdir / "medgemma_prompt.txt").write_text(prompt)
    if not os.environ.get("HF_TOKEN"):
        return {"status": "blocked", "prompt_saved": "medgemma_prompt.txt",
                "reason": ("MedGemma weights are gated (HAI-DEF terms, HF login). No HF token in this "
                           "environment, and the 4.69 GB mobile file download was never verified complete. "
                           "Prompt generated; run it in AI Studio / HF after terms acceptance. "
                           "No medical reasoning is fabricated here.")}
    return {"status": "blocked", "prompt_saved": "medgemma_prompt.txt",
            "reason": "HF_TOKEN present but gated-model inference not wired in this script version; run prompt manually."}

# ---------------------------------------------------------------- stage 6 virtual patient
def virtual_patient(dock_kcal, admet_lead, dose_mg) -> dict:
    """One-compartment PK + Emax PD. Every parameter is a stated assumption."""
    if dock_kcal is None:
        return {"status": "blocked", "reason": "No docking score supplied; PD anchor missing."}
    # Kd from docking score: dG = RT ln Kd  (crude; Vina score is not a true dG)
    R, T = 1.987e-3, 310.0  # kcal/mol/K, body temp
    kd_m = math.exp(dock_kcal / (R * T))
    mw = admet_lead.get("mw") or 400.0
    logp = admet_lead.get("logp_crippen", 2.0)
    # Assumptions (flagged, not measured):
    F = 0.7 if admet_lead.get("gi_absorption_high_boiled_egg_approx") else 0.3
    vd_l_per_kg = min(5.0, max(0.2, 0.6 * (10 ** (0.3 * (logp - 2)))))  # lipophilicity heuristic
    cl_base_l_h = 10.0  # placeholder typical small-molecule clearance, NOT measured
    ka = 1.0  # /h absorption, assumed
    scenarios = [
        {"name": "healthy adult", "age": 40, "weight_kg": 70, "egfr": 90, "liver": "normal", "other_meds": "none", "cl_factor": 1.0},
        {"name": "elderly, reduced kidney", "age": 72, "weight_kg": 65, "egfr": 35, "liver": "normal", "other_meds": "metformin", "cl_factor": 0.55},
        {"name": "liver impairment", "age": 55, "weight_kg": 80, "egfr": 80, "liver": "moderate impairment", "other_meds": "none", "cl_factor": 0.5},
        {"name": "CYP inhibitor co-medication", "age": 50, "weight_kg": 70, "egfr": 90, "liver": "normal", "other_meds": "strong CYP inhibitor (assumed)", "cl_factor": 0.4},
    ]
    out = []
    for s in scenarios:
        vd = vd_l_per_kg * s["weight_kg"]
        cl = cl_base_l_h * s["cl_factor"]
        ke = cl / vd
        dose_mol = dose_mg / 1000.0 / mw
        # Cmax approx for 1-compartment oral: tmax = ln(ka/ke)/(ka-ke)
        tmax = math.log(ka / ke) / (ka - ke) if ka != ke else 1 / ke
        cmax_m = (F * dose_mol * ka / (vd * (ka - ke))) * (math.exp(-ke * tmax) - math.exp(-ka * tmax))
        auc_m_h = F * dose_mol / cl
        occupancy = cmax_m / (cmax_m + kd_m)  # Emax fraction at Cmax
        out.append({**s, "vd_l": round(vd, 1), "cl_l_h_assumed": round(cl, 2),
                    "t_half_h": round(math.log(2) / ke, 2), "tmax_h": round(tmax, 2),
                    "cmax_um": round(cmax_m * 1e6, 3), "auc_um_h": round(auc_m_h * 1e6, 3),
                    "target_occupancy_at_cmax_pct": round(100 * occupancy, 2)})
    return {
        "status": "done (simulation)", "dose_mg_assumed": dose_mg,
        "kd_from_docking_um": round(kd_m * 1e6, 4),
        "assumptions": [
            f"Kd from Vina score {dock_kcal} kcal/mol via dG=RT ln Kd — crude, Vina ±1-2 kcal/mol means Kd off by ~5-25x.",
            f"Oral bioavailability F={F} assumed from BOILED-Egg GI flag, not measured.",
            f"Vd heuristic from logP ({vd_l_per_kg:.2f} L/kg), clearance base {cl_base_l_h} L/h placeholder — neither measured.",
            "ka=1/h assumed. No protein binding, no active metabolites, no transporter effects.",
            "Occupancy is a model fraction, NOT clinical effect. SGLT2 effect also depends on glucose load and kidney function.",
        ],
        "scenarios": out,
        "verdict": "Simulation for triage discussion only. Real PK/PD needs animal then human data.",
    }

# ---------------------------------------------------------------- report
def main():
    ap = argparse.ArgumentParser(description="LeadForge verification pipeline")
    ap.add_argument("--lead-id", required=True)
    ap.add_argument("--lead-smiles", required=True)
    ap.add_argument("--target", required=True)
    ap.add_argument("--uniprot", default="")
    ap.add_argument("--reference-name", default="reference")
    ap.add_argument("--reference-smiles", default="")
    ap.add_argument("--lead-dock", type=float, default=None, help="LeadForge Vina score kcal/mol")
    ap.add_argument("--reference-dock", type=float, default=None)
    ap.add_argument("--sequence-file", default="", help="FASTA or raw sequence of target")
    ap.add_argument("--dose-mg", type=float, default=10.0)
    ap.add_argument("--no-api", action="store_true", help="skip free-API attempts (offline)")
    ap.add_argument("--out", default="reports")
    a = ap.parse_args()

    sequence = ""
    if a.sequence_file:
        txt = Path(a.sequence_file).read_text()
        sequence = "".join(l.strip() for l in txt.splitlines() if not l.startswith(">"))
    outdir = Path(a.out); inputs = Path("inputs") / a.lead_id
    stages = {}
    # 1 docking
    if a.lead_dock is not None and a.reference_dock is not None:
        stages["1_docking"] = {"status": "done (supplied LeadForge result)",
            "lead_kcal_mol": a.lead_dock, "reference_kcal_mol": a.reference_dock,
            "delta": round(a.lead_dock - a.reference_dock, 2),
            "note": "More negative = stronger predicted binding. Vina noise ±1-2 kcal/mol; "
                    "a delta inside that band is not a proven win."}
    else:
        stages["1_docking"] = {"status": "blocked", "reason": "Docking scores not supplied."}
    # 2 boltz/chai
    stages["2_structure_binding"] = stage_boltz(sequence, a.lead_smiles, a.reference_smiles, inputs, not a.no_api)
    # 3 admet
    stages["3_admet_lead"] = admet(a.lead_smiles)
    if a.reference_smiles:
        stages["3_admet_reference"] = admet(a.reference_smiles)
    # 4 cellgemma
    stages["4_cellgemma"] = stage_cellgemma(a.lead_id, a.lead_smiles, not a.no_api)
    # 5 medgemma
    stages["5_medgemma"] = stage_medgemma(a.lead_id, a.target, stages["3_admet_lead"], inputs)
    # 6 virtual patient
    stages["6_virtual_patient"] = virtual_patient(a.lead_dock, stages["3_admet_lead"], a.dose_mg)

    report = {"lead_id": a.lead_id, "target": a.target, "uniprot": a.uniprot,
              "reference": a.reference_name, "date": str(date.today()), "stages": stages,
              "overall": "Triage only. Lab assay decides. No cure claim."}
    outdir.mkdir(parents=True, exist_ok=True)
    stem = outdir / f"verify-{a.lead_id}-{date.today()}"
    stem.with_suffix(".json").write_text(json.dumps(report, indent=2))

    lines = [f"# LeadForge Verify — {a.lead_id} vs {a.reference_name} ({a.target} {a.uniprot})",
             f"Date: {date.today()}", "", HEADER]
    for name, s in stages.items():
        lines += [f"## Stage {name} — {s.get('status','?')}", "```json",
                  json.dumps(s, indent=2), "```", ""]
    lines.append("**Overall: triage only. Lab assay decides. No cure claim.**")
    stem.with_suffix(".md").write_text("\n".join(lines))
    print(f"Wrote {stem}.md and {stem}.json")
    for name, s in stages.items():
        print(f"  {name}: {s.get('status')}")

if __name__ == "__main__":
    main()
