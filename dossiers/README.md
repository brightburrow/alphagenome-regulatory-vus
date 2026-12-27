# Bench-Ready Gene Dossiers: Non-Splicing Cis-Regulatory VUS

> **Research-Use Notice:** All predictions, transcription factor disruption profiles,
> dual-luciferase cloning primers, and blood/LCL allele-specific expression (ASE)
> assay designs below are **computational molecular/functional hypotheses for
> non-commercial experimental research prioritization** (AlphaGenome non-commercial
> terms: https://alphagenome.google/terms). They are **not** clinical diagnoses,
> variant classifications, or therapeutic recommendations.

Each 1-page dossier isolates one gene group from our empirically calibrated,
zero-prior-art shortlist of **17 never-assayed, ultra-rare (gnomAD v4 all-ancestry
`AF < 1e-4`, 11/17 absent) non-splicing cis-regulatory ClinVar VUS** across 7
dosage-sensitive clinical genes:

| Dossier | Gene(s) | Disease / Actionability | Variants | Core Mechanism | Recommended Bench Assay |
|---|---|---|---:|---|---|
| [BRCA1_PolyA_dossier.md](./BRCA1_PolyA_dossier.md) | *BRCA1* | Hereditary Breast & Ovarian Cancer (HBOC) | 1 | Canonical 3'-UTR `AATAAA -> AATAAT` PolyA destruction (`-20 bp` from MANE TES) | `psiCHECK-2` / `pmirGLO` 3'-UTR PolyA reporter + LCL ASE RT-qPCR (`20.93 TPM`) |
| [PTEN_NRF1_Promoter_dossier.md](./PTEN_NRF1_Promoter_dossier.md) | *PTEN* | PTEN Hamartoma Tumor Syndrome / Cowden | 4 | Core promoter `EH38E2914737` `NRF1` motif collapse (`c.-1125..-1121`) | `pGL4.10` promoter dual-luciferase + Blood/LCL ASE RT-qPCR (`44.81 / 56.11 TPM`) |
| [APC_Prom1B_NRF1_dossier.md](./APC_Prom1B_NRF1_dossier.md) | *APC* | GAPPS / Familial Adenomatous Polyposis (FAP) | 8 | Promoter 1B `EH38E3654283` `NRF1` loss + reciprocal `YY1` gain (`-86..-95 bp` upstream of GAPPS `c.-190`) | `pGL4.10` Promoter 1B dual-luciferase (incl. GAPPS `c.-190G>A` pos ctrl) + Prom1B LCL ASE (`9.40 TPM`) |
| [MSH2_RB1_Promoter_dossier.md](./MSH2_RB1_Promoter_dossier.md) | *MSH2*, *RB1* | Lynch Syndrome; Hereditary Retinoblastoma | 2 | *MSH2* palindromic `NRF1` core promoter (`EH38E3342607`); *RB1* `CREB1/SP1` promoter (`EH38E3065557`, `AVI=14.15` rescue) | `pGL4.10` promoter dual-luciferase + LCL (`+RNAinsight`) / Blood ASE RT-qPCR |
| [HBA2_ANKRD26_BlindSpot_dossier.md](./HBA2_ANKRD26_BlindSpot_dossier.md) | *HBA2*, *ANKRD26* | Alpha-Thalassemia; Thrombocytopenia 2 / Myeloid Malignancy | 2 | *HBA2* SP1/KLF4 GC-box (`AVI=0.78` total rescue); *ANKRD26* 5'-UTR gain-of-expression (`AVI=13.00` rescue) | Erythroid/megakaryocytic (`K562`/`HEL`) `pGL4.10` dual-luciferase + direct blood *HBA2* RT-qPCR |

Every coordinate, reference base, motif, gnomAD v4 subpopulation count, GTEx v10/v8
expression value, and cloning primer pair is deterministically verified offline by
`./verify.sh` against frozen snapshots in `../data/`.
