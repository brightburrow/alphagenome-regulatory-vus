# Gene Dossier: *BRCA1* Canonical 3'-UTR Polyadenylation Signal VUS (`c.*1363A>T`)

**BrightBurrow Labs** | `research@brightburrowlabs.com` | https://brightburrowlabs.com | Zenodo DOI: https://doi.org/10.5281/zenodo.25672218  
*Computational molecular hypothesis for non-commercial experimental research only (AlphaGenome Terms: https://alphagenome.google/terms). Not a clinical diagnosis.*

---

## 1. Executive Summary
- **Candidate:** *BRCA1* (`ENST00000357654.9`, MANE Select, `-` strand) **`c.*1363A>T`** (`chr17:43044315:T>A`, ClinVar **`VCV000438907`**, `rs1332532415`, submitted by **Quest Diagnostics**).
- **Molecular Mechanism:** Directly mutates the canonical hexameric cleavage and polyadenylation signal (PAS) **`AATAAA -> AATAAT`** positioned exactly **20 bp upstream** of the *BRCA1* MANE Select transcript end site (`chr17:43044295`). In our Phase 1 ClinVar calibration (`n = 14` P/LP 3'-UTR PolyA controls vs. `75` `>=2*` Benign 3'-UTR controls), live AlphaGenome 2 `RNA_SEQ_gene` achieves **AUROC `0.9629` [0.8777–1.0000]** and **92.9% sensitivity at 95% specificity** (`13/14`, `110x` median enrichment).
- **Prior-Art & Rarity Audit:** Ultra-rare singleton in gnomAD v4 (**`AC = 1`**, `genome:nfe_XX 1/39,356 = 2.54e-5`). Zero prior functional assays, minigene/luciferase reports, or literature mentions across PubMed, Europe PMC, OpenAlex, bioRxiv, and ClinVar submission notes.

---

## 2. Quantitative Multi-Modality Profile

| Field | Verified Value |
|---|---|
| GRCh38 / HGVS / VCV | `chr17:43044315:T>A` \| `NM_007294.4:c.*1363A>T` \| `VCV000438907` (`rs1332532415`) |
| 21-bp Sense-Strand Context (`-` strand) | `CTGCAAATAA[A>T]CTTGGTAGCA` (**`AATAAA` -> `AATAAT`**) |
| Distance to MANE TES / TSS | `-20 bp` upstream of TES (`chr17:43044295`); `+81,049 bp` from TSS (`chr17:43125364`) |
| Live AG2 Breast Epithelium (`UBERON:0008367`) | **`PolyA = 0.8676`**, **`RNA_SEQ = -0.3258`**, `CAGE = +0.0188`, `DNase = 0.0186`, `Splice = 0.0470` |
| Live AG2 GM12878 LCL (`EFO:0002784`) | **`PolyA = 1.710`**, **`RNA_SEQ = -0.189`**, `CAGE = -0.024`, `DNase = -0.020` |
| Top Disrupted ENCODE ChIP-seq Tracks (LCL) | `POLR2AphosphoS2 (-0.13)`, `POLR2AphosphoS5 (-0.12 / -0.11)` (classic 3'-end Pol II termination defect) |
| Precomputed Atlas AVI Phred | `22.40` (above Phase 1 3'-UTR PolyA 95%Sp threshold `18.71`) |
| GTEx v10 / v8 Median Expression | Whole Blood: `0.95 / 0.88 TPM` \| **EBV-LCL: `20.93 / 19.77 TPM`** |
| Clickable AlphaGenome Atlas Link | [Inspect chr17:43044315:T>A in AlphaGenome Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr17:43044315:T%3EA&m=variant&lItems=avi,section:RNA_SEQ,section:POLYADENYLATION&f=BIOSAMPLE_NAME:GM12878) |

---

## 3. Bench-Ready Validation Protocol (~2 Weeks, ~$500–$1,500)

1. **Primary Assay — Dual-Luciferase 3'-UTR PolyA Reporter (`psiCHECK-2` or `pmirGLO`):**
   - Clone the verified **481-bp** genomic amplicon spanning the distal *BRCA1* 3'-UTR, canonical `AATAAA` PAS (`chr17:43044315`), MANE TES (`43044295`), and downstream U/GU-rich element (`DSE`) downstream of *Renilla* (or *Firefly*) luciferase (replacing the vector SV40 late polyA signal or testing tandem PAS usage via 3'-RACE + qPCR).
   - Compare WT (`AATAAA`) vs. Mutant (`c.*1363A>T`, `AATAAT`) and a synthetic PAS-deletion (`AATGAA` / `AAGAAA`) positive control in MCF-7 / HEK293T cells (biological triplicates, normalized to internal control luciferase).
2. **Orthogonal Patient-Derived Assay — LCL Allele-Specific Expression (ASE) & 3'-RACE:**
   - Because *BRCA1* is robustly expressed in EBV-transformed lymphocytes (**`20.93 TPM` in GTEx v10**, vs. `0.95 TPM` in Whole Blood) and AlphaGenome 2 predicts strong concordant LCL polyA disruption (`PolyA = 1.710`, `RNA = -0.189`), patient-derived LCLs (or PHA-stimulated lymphocytes) enable direct 3'-RACE for read-through transcripts plus coding-SNP ASE RT-qPCR (`+RNAinsight` / carrier follow-up via Quest Diagnostics).

### Verified Cloning Primers (GRCh38, Salt-Adjusted GC `Tm`, Offline-Verified by `./verify.sh`)
- **Forward (`5'->3'`):** `GCCACCTCAGACTTCTGACCTTGC` (`chr17:43044099`, 24 nt, `GC = 58.3%`, `Tm = 60.8 °C`)
- **Reverse (`5'->3'`):** `GACAGATCCCACCAGGAAGGAAGC` (`chr17:43044579`, 24 nt, `GC = 58.3%`, `Tm = 60.8 °C`, `ΔTm = 0.0 °C`)
- **Amplicon:** **481 bp** (`chr17:43044099–43044579`, encompasses `c.*1363A>T`, MANE TES `43044295`, and downstream DSE; add restriction/Gibson overhangs matched to target vector; recall *BRCA1* is on `-` strand so orient `chr17:43044579 -> 43044099` sense `5'->3'` in the reporter!).
