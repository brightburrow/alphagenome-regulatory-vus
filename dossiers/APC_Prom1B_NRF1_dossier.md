# Gene Dossier: *APC* Promoter 1B `NRF1`/`YY1` Switch VUS Cluster (`c.-285` to `c.-276`)

**BrightBurrow Labs** | `research@brightburrowlabs.com` | https://brightburrowlabs.com | Zenodo DOI: https://doi.org/10.5281/zenodo.25672218  
*Computational molecular hypothesis for non-commercial experimental research only (AlphaGenome Terms: https://alphagenome.google/terms). Not a clinical diagnosis.*

---

## 1. Executive Summary
- **Candidates:** Eight ultra-rare ClinVar VUS concentrated within a **10-bp** footprint (`chr5:112707433–112707442`, `NM_001127511.3:c.-285G>C` through `c.-276C>A/G`) inside *APC* **Promoter 1B** (`EH38E3654283`, `DNase Z = 7.08`, `H3K4me3 Z = 6.07`), all submitted by **Labcorp/Invitae**.
- **Molecular Mechanism:** Pathogenic point mutations in *APC* Promoter 1B (`c.-190G>A`, `c.-191T>C`, `c.-192A>G`, `c.-195A>C`) cause **Gastric Adenocarcinoma and Proximal Polyposis of the Stomach (GAPPS)** by disrupting a `YY1` binding site at `chr5:112707523–112707528` (Li et al., *AJHG* 2016). Remarkably, our 8 never-assayed VUS sit **86–95 bp upstream** of the GAPPS `YY1` motif (`-85..-76 bp` upstream of Promoter 1B TSS `112707518`) in the palindromic **`GCGCCTGCGC`** `NRF1` motif, where AlphaGenome 2 predicts a unified **reciprocal `NRF1` loss (`-0.39` to `-0.87`) coupled to ectopic `YY1` gain (`+0.46` to `+0.78`) on GM12878 LCL ENCODE ChIP-seq tracks**, driving concordant colonic mucosa (`CAGE -0.21 to -0.37`, `RNA -0.08 to -0.13`, `DNase 0.20–0.32`) and GM12878 LCL (`CAGE -0.19 to -0.31`, `DNase -0.36 to -0.59`) transcriptional repression with `Splice = 0.000`.
- **Prior-Art & Rarity Audit:** **5/8 completely absent from gnomAD v4** (`AC = 0`); `3/8` ultra-rare (`AC = 1–4`, max subpop `AF <= 5.18e-5 < 1e-4`). Zero prior functional luciferase/ASE publications on the `c.-285..-276` `NRF1` motif across PubMed, Europe PMC, OpenAlex, and ClinVar notes.

---

## 2. Shortlisted Variants & AlphaGenome 2 Profiles

| # | Prom1B HGVS (`NM_001127511.3`) | GRCh38 | ClinVar VCV | gnomAD v4 | Colon CAGE | Colon RNA | LCL CAGE | LCL DNase | Top ENCODE TFs (LCL) | AVI | Atlas Link |
|---:|---|---|---|---|---:|---:|---:|---:|---|---:|---|
| 7 | `c.-278C>A` | `chr5:112707440:C>A` | `VCV000645275` | `ABSENT` | `-0.368` | `-0.114` | `-0.261` | `-0.444` | `NRF1(-0.86/-0.56); YY1(+0.66)` | `22.43` | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr5:112707440:C%3EA&m=variant&lItems=avi,section:CAGE,section:DNASE,section:CHIP_TF,section:RNA_SEQ&f=BIOSAMPLE_NAME:GM12878) |
| 8 | `c.-283G>C` | `chr5:112707435:G>C` | `VCV001018804` | `ABSENT` | `-0.343` | `-0.129` | `-0.306` | `-0.589` | `NRF1(-0.61/-0.42); YY1(+0.52)` | `17.68` | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr5:112707435:G%3EC&m=variant&lItems=avi,section:CAGE,section:DNASE,section:CHIP_TF,section:RNA_SEQ&f=BIOSAMPLE_NAME:GM12878) |
| 9 | `c.-280T>C` | `chr5:112707438:T>C` | `VCV000537629` | `AC=1` (`afr_XX 1/22,166`) | `-0.344` | `-0.106` | `-0.310` | `-0.432` | `YY1(+0.72); NRF1(-0.39/-0.33)` | `16.68` | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr5:112707438:T%3EC&m=variant&lItems=avi,section:CAGE,section:DNASE,section:CHIP_TF,section:RNA_SEQ&f=BIOSAMPLE_NAME:GM12878) |
| 10 | `c.-276C>A` | `chr5:112707442:C>A` | `VCV000469874` | `AC=4` (`afr_XY 1/19,304`) | `-0.310` | `-0.103` | `-0.281` | `-0.457` | `NRF1(-0.81/-0.53); YY1(+0.78)` | `18.80` | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr5:112707442:C%3EA&m=variant&lItems=avi,section:CAGE,section:DNASE,section:CHIP_TF,section:RNA_SEQ&f=BIOSAMPLE_NAME:GM12878) |
| 11 | `c.-276C>G` | `chr5:112707442:C>G` | `VCV001044099` | `ABSENT` | `-0.301` | `-0.108` | `-0.266` | `-0.408` | `YY1(+0.69); NRF1(-0.66/-0.46)` | `19.27` | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr5:112707442:C%3EG&m=variant&lItems=avi,section:CAGE,section:DNASE,section:CHIP_TF,section:RNA_SEQ&f=BIOSAMPLE_NAME:GM12878) |
| 12 | `c.-279G>A` | `chr5:112707439:G>A` | `VCV001034937` | `AC=1` (`nfe_XX 1/76,746`) | `-0.302` | `-0.094` | `-0.234` | `-0.358` | `NRF1(-0.87); YY1(+0.76); EGR1(+0.67)` | `20.56` | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr5:112707439:G%3EA&m=variant&lItems=avi,section:CAGE,section:DNASE,section:CHIP_TF,section:RNA_SEQ&f=BIOSAMPLE_NAME:GM12878) |
| 13 | `c.-283G>T` | `chr5:112707435:G>T` | `VCV001379550` | `ABSENT` | `-0.269` | `-0.087` | `-0.228` | `-0.402` | `YY1(+0.48); NRF1(-0.44/-0.32)` | `16.95` | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr5:112707435:G%3ET&m=variant&lItems=avi,section:CAGE,section:DNASE,section:CHIP_TF,section:RNA_SEQ&f=BIOSAMPLE_NAME:GM12878) |
| 14 | `c.-285G>C` | `chr5:112707433:G>C` | `VCV002968582` | `ABSENT` | `-0.208` | `-0.084` | `-0.192` | `-0.359` | `YY1(+0.46); NRF1(-0.39/-0.29)` | `11.94` | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr5:112707433:G%3EC&m=variant&lItems=avi,section:CAGE,section:DNASE,section:CHIP_TF,section:RNA_SEQ&f=BIOSAMPLE_NAME:GM12878) |

*Note:* All 8 variants score `Splice = 0.000` and `PolyA = 0.000`; `7/8` have `AVI Phred < 21.1` (highlighting why live AlphaGenome 2 `CAGE`/`CHIP_TF` calibration rescues this cluster).

---

## 3. Bench-Ready Validation Protocol (One Single Construct Covers All 8 VUS + Positive Control!)

1. **Primary Assay — `pGL4.10` *APC* Promoter 1B Dual-Luciferase Panel (InSiGHT / GAPPS Reference Assay):**
   - Our single verified **489-bp** amplicon (`chr5:112707167–112707655`) spans **all 8 `NRF1` VUS (`112707433–112707442`), the Promoter 1B TSS (`112707518`), AND the gold-standard pathogenic GAPPS `YY1` control `c.-190G>A` (`112707528`)** in one construct!
   - Test WT, `c.-190G>A` (pathogenic positive control), and the 8 site-directed mutants in gastric/colonic epithelial cells (AGS, MKN45, or HCT116) plus HEK293T; optional EMSA / ChIP-qPCR for `NRF1` and `YY1` tests the predicted reciprocal TF switch directly.
2. **Orthogonal Patient Assay — Promoter-1B-Specific LCL ASE RT-qPCR:**
   - *APC* is expressed in EBV-LCLs (**`9.40 TPM` GTEx v10; `8.74 TPM` v8**; Whole Blood `1.99 TPM`), enabling exon-1B-specific allele-specific expression RT-qPCR in carriers from Labcorp/Invitae or InSiGHT registries (using standard heterozygous coding SNPs in exon 16).

### Verified Cloning Primers (GRCh38, Non-Coding Exon 1B, Salt-Adjusted GC `Tm`, Offline-Verified by `./verify.sh`)
- **Forward (`5'->3'`):** `TCTTATGAGCCCTTGTGGGGCTGG` (`chr5:112707167`, 24 nt, `GC = 58.3%`, `Tm = 60.8 °C`)
- **Reverse (`5'->3'`):** `CAGTACCTGGGAACAGCATCGAGC` (`chr5:112707655`, 24 nt, `GC = 58.3%`, `Tm = 60.8 °C`, `ΔTm = 0.0 °C`)
- **Amplicon:** **489 bp** (`chr5:112707167–112707655`, `+` strand, covers all 8 VUS + Prom1B TSS + GAPPS `c.-190G>A` positive control).
