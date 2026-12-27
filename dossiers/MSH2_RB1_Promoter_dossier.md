# Gene Dossier: *MSH2* (`c.-228C>T`) and *RB1* (`c.-114A>G`) Core-Promoter VUS

**BrightBurrow Labs** | `research@brightburrowlabs.com` | https://brightburrowlabs.com | Zenodo DOI: https://doi.org/10.5281/zenodo.25672218  
*Computational molecular hypothesis for non-commercial experimental research only (AlphaGenome Terms: https://alphagenome.google/terms). Not a clinical diagnosis.*

---

## 1. Executive Summary
This dossier pairs two never-assayed, ultra-rare hereditary cancer core-promoter VUS directly testable via both `pGL4.10` dual-luciferase assays and patient-derived blood/LCL allele-specific expression (ASE):
1. ***MSH2* `c.-228C>T` (Lynch Syndrome; `#6`):** `chr2:47402964:C>T` (`VCV001789080`, `rs1349875976`, **Ambry Genetics**; singleton `gnomAD AC = 1`, `genome:nfe_XX 1/39,366 = 2.54e-5`). Mutates the central base of the **14-bp palindromic `GCGCAGGCATGCGC` `NRF1` motif** inside ENCODE PLS **`EH38E3342607`** (`-192 bp` upstream of MANE TSS `chr2:47403156`), collapsing both GM12878 LCL ENCODE `NRF1` ChIP-seq replicates (`-1.26 / -0.77`), colonic mucosa `CAGE (-0.219)` & `RNA (-0.116)` (`ChIP_TF = 0.441`), and LCL `CAGE (-0.255)`, `RNA (-0.143)`, & `DNase (-0.412)` with `Splice = 0.000`.
2. ***RB1* `c.-114A>G` (Hereditary Retinoblastoma; `#15`):** `chr13:48303799:A>G` (`VCV003605612`, **Labcorp/Invitae**; **completely absent from gnomAD v4**, `AC = 0`). Disrupts the core **`CREB1` (`-0.44 / -0.28`) / `SP1` (`-0.30`)** promoter element inside ENCODE PLS **`EH38E3065557`** (`+48 bp` downstream of MANE TSS `chr13:48303751`, `0` uATG artifacts), driving strong `CAGE (-0.592)`, `DNase (-0.449)`, and `RNA (-0.136)` repression in GM12878 LCL (`64.37 TPM` ubiquitous expression proxy, as observed retinal ChIP-TF tracks are unavailable in AlphaGenome 2) despite a sub-threshold global **`AVI Phred = 14.15`** (an AlphaGenome 2 live-modality rescue!).

---

## 2. Quantitative Multi-Modality Comparison

| Metric | *MSH2* `c.-228C>T` (`#6`) | *RB1* `c.-114A>G` (`#15`) |
|---|---|---|
| GRCh38 / MANE Transcript | `chr2:47402964:C>T` \| `ENST00000233146.7` | `chr13:48303799:A>G` \| `ENST00000267163.6` |
| ClinVar VCV / Submitter | `VCV001789080` (`rs1349875976`) \| Ambry Genetics | `VCV003605612` \| Labcorp/Invitae |
| gnomAD v4 All-Ancestry | `AC = 1` (`genome:nfe_XX 1/39,366`) | `ABSENT` (`AC = 0`) |
| ENCODE cCRE & Distance to TSS | `EH38E3342607` (PLS; DNase `Z=5.84`, H3K4me3 `Z=5.89`); `-192 bp` | `EH38E3065557` (PLS; DNase `Z=6.24`, H3K4me3 `Z=6.42`); `+48 bp` |
| 21-bp Sense Context (`+` strand) | `TAGGCGCAGG[C>T]ATGCGCAGTA` (`GCGCAGGCATGCGC` NRF1) | `GGGGACGTTG[A>G]AATTATTTTT` (`0` uATG created/lost) |
| Live AG2 Primary Tissue Scores | Colon: `CAGE=-0.219`, `RNA=-0.116`, `ChIP_TF=0.441`, `DNase=0.184`, `Splice=0.000` | GM12878 LCL: `CAGE=-0.592`, `RNA=-0.136`, `ChIP_TF=0.445`, `DNase=0.449`, `Splice=0.009` |
| Live AG2 GM12878 LCL Scores | `CAGE=-0.255`, `RNA=-0.143`, `DNase=-0.412` | `CAGE=-0.592`, `RNA=-0.136`, `DNase=-0.449` |
| Top ENCODE ChIP-seq TFs (LCL) | `NRF1 (-1.26 / -0.77)`, `CTCF (+0.32)` | `CREB1 (-0.44 / -0.28)`, `SP1 (-0.30)` |
| Precomputed Atlas AVI Phred | `23.90` | **`14.15`** *(Global AVI blind-spot rescue)* |
| GTEx v10 / v8 Blood & LCL TPM | Blood `0.56 / 1.36` \| **LCL `13.64 / 34.55 TPM`** | **Blood `7.54 / 6.79`** \| **LCL `64.37 / 60.61 TPM`** |
| Clickable AlphaGenome Atlas Link | [Inspect MSH2 c.-228C>T](https://deepmind.google.com/science/alphagenome/atlas?q=chr2:47402964:C%3ET&m=variant&lItems=avi,section:CAGE,section:DNASE,section:CHIP_TF,section:RNA_SEQ&f=BIOSAMPLE_NAME:GM12878) | [Inspect RB1 c.-114A>G](https://deepmind.google.com/science/alphagenome/atlas?q=chr13:48303799:A%3EG&m=variant&lItems=avi,section:CAGE,section:DNASE,section:CHIP_TF,section:RNA_SEQ&f=BIOSAMPLE_NAME:GM12878) |

---

## 3. Bench-Ready Validation Protocols & Verified Pre-ATG Cloning Primers (Salt-Adjusted GC `Tm`)

1. ***MSH2* `c.-228C>T` (`pGL4.10` Pre-ATG Promoter + Ambry `+RNAinsight` / LCL ASE):**
   - Clone the **462-bp** core promoter amplicon (`chr2:47402728–47403189`, covers `c.-228C>T` and MANE TSS `47403156`, terminating **3 bp strictly upstream** of the native *MSH2* CDS `ATG` at `47403192` with `0` post-TSS internal ATGs) into `pGL4.10` and assay in HCT116/SW480 + HEK293T cells. In parallel, because *MSH2* is expressed at **`13.64–34.55 TPM`** in EBV-LCLs and the ClinVar submitter is Ambry Genetics, carrier PHA-stimulated lymphocytes/LCLs can be tested directly by ASE RT-qPCR.
   - **Forward (`5'->3'`):** `TACTGGGAGGAGGAGGAAGGCTAG` (`chr2:47402728`, 24 nt, `GC = 58.3%`, `Tm = 60.8 °C`)
   - **Reverse (`5'->3'`):** `CGAAACCTCCTCACCTCCTGGTTG` (`chr2:47403189`, 24 nt, `GC = 58.3%`, `Tm = 60.8 °C`, `ΔTm = 0.0 °C`)
2. ***RB1* `c.-114A>G` (`pGL4.10` Pre-ATG Promoter + Direct Blood/LCL ASE):**
   - Clone the **490-bp** core promoter amplicon (`chr13:48303404–48303893`, covers known pathogenic `c.-198`/`c.-187` controls, MANE TSS `48303751`, and `c.-114A>G`, terminating **20 bp strictly upstream** of the native *RB1* CDS `ATG` at `48303913` with `0` post-TSS internal ATGs; use Q5 High-GC Enhancer / 5% DMSO for the CpG-rich reverse primer) into `pGL4.10` and assay in Y79/WERI-Rb1 retinoblastoma (validating retinal relevance beyond our GM12878 LCL proxy) and HEK293T cells. High expression in both **Whole Blood (`7.54 TPM`)** and **LCL (`64.37 TPM`)** enables immediate peripheral blood ASE confirmation.
   - **Forward (`5'->3'`):** `GCACTAGCCAGATATTCCCTGCGG` (`chr13:48303404`, 24 nt, `GC = 58.3%`, `Tm = 60.8 °C`)
   - **Reverse (`5'->3'`):** `AGCCAGCGAGCTGTGGAGGAG` (`chr13:48303893`, 21 nt, `GC = 66.7%`, `Tm = 60.2 °C`, `ΔTm = 0.6 °C`)
