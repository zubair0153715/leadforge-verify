# LeadForge Verify

Multi-stage verification pipeline for a LeadForge docking lead.
Built 2026-12-23 for Zubair Ali (2nd-year Pharm-D, SMBBMU Larkana).

> **Prediction is triage, not proof. Only a lab assay decides.**
> Virtual patient is a computer simulation, not a real patient. No cure claims.
> Blocked stages say blocked — no number is invented.

## Stages

| # | Stage | Method | Free route |
|---|-------|--------|------------|
| 1 | Docking input | LeadForge Vina score vs reference drug (supplied) | local |
| 2 | Structure + binding | Boltz-2 affinity / Chai-1 structure | HF Space (browser), Colab T4, Chai lab web |
| 3 | ADMET | RDKit: MW, logP, TPSA, Lipinski, Veber, PAINS/Brenk, QED, ESOL, BOILED-Egg approx | local, deterministic |
| 4 | Cell response | CellGemma (google/cellgemma-e4b, Apache 2.0) | HF Space signed-in browser / Colab T4 |
| 5 | Medical reasoning | MedGemma prompt generation | gated (HAI-DEF terms) — blocked without access |
| 6 | Virtual patient | 1-compartment PK + Emax PD, 4 scenarios (age/weight/eGFR/liver/co-meds) | local simulation, assumptions listed |

AlphaFold 3 is **not** used: its weights are restricted (non-commercial, access by
request). Boltz-2 is MIT-licensed and also predicts binding affinity.

## Run

```bash
~/workspace/.venv-fc/bin/python verify.py \
  --lead-id CHEMBL5288495 \
  --lead-smiles 'CCc1ccc(Cc2cc([C@@H]3O[C@H](CO)C(F)(F)[C@H](O)[C@H]3O)ccc2Cl)cc1' \
  --target 'SGLT2 (SLC5A2)' --uniprot P31639 \
  --reference-name dapagliflozin \
  --reference-smiles 'CCOC1=CC=C(C=C1)CC2=C(C=CC(=C2)[C@H]3[C@@H]([C@H]([C@@H]([C@H](O3)CO)O)O)O)Cl' \
  --lead-dock -7.03 --reference-dock -4.84 \
  --sequence-file inputs/sglt2_P31639.fasta --dose-mg 10
```

Output: `reports/verify-<lead>-<date>.md` + `.json`, and runnable
Boltz-2 YAML / Chai-1 FASTA / MedGemma prompt under `inputs/<lead>/`.
Use `--no-api` to skip free-API attempts offline.

## First test — SGLT2 lead CHEMBL5288495 vs dapagliflozin (2026-12-23)

- **Docking:** lead −7.03 vs dapagliflozin −4.84 kcal/mol (delta −2.19; Vina noise ±1–2, so not a proven win).
- **Boltz-2/Chai-1:** blocked from VM (Space API 404/browser-only, daily limit used earlier that day). Inputs generated for browser/Colab.
- **ADMET (RDKit):** lead MW 412.86, logP 3.28, TPSA 69.9, QED 0.705, 0 Lipinski violations, no PAINS/Brenk alerts, ESOL logS −5.62 (poorly soluble — worse than dapagliflozin −4.62), GI absorption high (approx), BBB permeant (approx — a flag for a kidney target).
- **CellGemma:** blocked (ZeroGPU unauthenticated quota; signed-in browser route works). Cancer cell lines only — for SGLT2 this would be a stress signal, not efficacy.
- **MedGemma:** blocked (gated weights, no token). Prompt generated.
- **Virtual patient (10 mg assumed):** Kd from docking ≈ 11 µM → occupancy at Cmax ≈ 1.2% in the healthy scenario. That is the honest lesson: a Vina score is not potency (real dapagliflozin is nanomolar). Simulation assumptions are listed in the report; nothing here is a dose recommendation.

## Limits

- Docking/Boltz/CellGemma/MedGemma/virtual-patient are all triage layers.
- CYP, hERG, Ames, clearance are not computed — they need a web ADMET run (Vecura/SwissADME/pkCSM) or lab data.
- SGLT2 is a membrane transporter; structure prediction without membrane/MAP17 partner is approximate.
- Only a lab assay decides.
