# Gene Dossier: *PTEN* Core-Promoter `NRF1` Motif VUS Cluster (`c.-1125` to `c.-1121`)

**BrightBurrow Labs** | `research@brightburrowlabs.com` | https://brightburrowlabs.com | Zenodo DOI: https://doi.org/10.5281/zenodo.25672218  
*Computational molecular hypothesis for non-commercial experimental research only (AlphaGenome Terms: https://alphagenome.google/terms). Not a clinical diagnosis.*

---

## 1. Executive Summary
- **Candidates:** Four tightly clustered ClinVar VUS spanning 5 consecutive bases (`chr10:87863344–87863348`, **`c.-1125G>C`, `c.-1125G>T`, `c.-1122C>T`, `c.-1121A>T`**) inside the active *PTEN* core promoter ENCODE PLS **`EH38E2914737`** (`DNase Z = 6.11`, `H3K4me3 Z = 6.55`; `-281` to `-277 bp` upstream of MANE Select `ENST00000371953.8` TSS `chr10:87863625`), submitted by **GeneDx** and **Ambry Genetics**.
- **Molecular Mechanism & Spielmann Rescue:** All 4 variants strike the exact **`NRF1`** core-promoter binding footprint (`GGGCATGCT`), causing **the largest `CHIP_TF` (`NRF1`) collapse in our entire 28-gene screen (`-1.43` to `-1.61` across both independent ENCODE single-ended and paired-ended `NRF1` ChIP-seq replicates in GM12878 LCL)**, accompanied by severe `CAGE` (`-0.70` to `-0.74`) and `DNase` (`-0.47` to `-0.57`) loss. Crucially, consistent with Spielmann et al. (2026) (`10.21203/rs.3.rs-11719218/v1`), gene-body `RNA_SEQ` (`-0.034` to `-0.047`) understates the local `CAGE` signal by **`15.3–21.4×` (cluster median `17.5×`; lead variant `c.-1122C>T` `15.9×`)**—meaning any `RNA_SEQ`-only screen misses this entire Cowden/PHTS promoter hotspot.
- **Prior-Art & Rarity Audit:** **3/4 completely absent from gnomAD v4** (`AC = 0`); `c.-1125G>T` is a singleton (`AC = 1`, `exome:fin_XY 1/11,426 = 8.75e-5`). Zero prior functional assays across PubMed, Europe PMC, OpenAlex, and ClinVar notes (distinct from the downstream pathogenic Cowden promoter mutations around `c.-900..-800` and `c.-1084`; note bidirectional `KLLN` orientation should be documented in reporter controls).

---

## 2. Shortlisted Variants & AlphaGenome 2 Profiles (`EFO:0002784` GM12878 LCL)

| # | HGVS (`ENST00000371953.8`) | GRCh38 | ClinVar VCV (`rsID`) | Submitter | gnomAD v4 | CAGE | RNA | DNase | Top ENCODE ChIP-seq (`NRF1` SE / PE) | AVI | Atlas Link |
|---:|---|---|---|---|---|---:|---:|---:|---|---:|---|
| 2 | `c.-1122C>T` | `chr10:87863347:C>T` | `VCV000488922` (`rs1554889846`) | GeneDx | `ABSENT` | `-0.741` | `-0.047` | `-0.571` | `NRF1 (-1.61 / -1.02)` | `23.47` | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr10:87863347:C%3ET&m=variant&lItems=avi,section:CAGE,section:DNASE,section:CHIP_TF,section:RNA_SEQ&f=BIOSAMPLE_NAME:GM12878) |
| 3 | `c.-1121A>T` | `chr10:87863348:A>T` | `VCV000234686` (`rs876661162`) | GeneDx | `ABSENT` | `-0.730` | `-0.038` | `-0.551` | `NRF1 (-1.58 / -1.01)` | `19.98` | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr10:87863348:A%3ET&m=variant&lItems=avi,section:CAGE,section:DNASE,section:CHIP_TF,section:RNA_SEQ&f=BIOSAMPLE_NAME:GM12878) |
| 4 | `c.-1125G>C` | `chr10:87863344:G>C` | `VCV001799011` (`rs2493583133`) | Ambry | `ABSENT` | `-0.719` | `-0.034` | `-0.511` | `NRF1 (-1.52 / -0.95)` | `22.14` | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr10:87863344:G%3EC&m=variant&lItems=avi,section:CAGE,section:DNASE,section:CHIP_TF,section:RNA_SEQ&f=BIOSAMPLE_NAME:GM12878) |
| 5 | `c.-1125G>T` | `chr10:87863344:G>T` | `VCV001799026` (`rs2493583133`) | Ambry | `AC=1` (`fin_XY 1/11,426`) | `-0.696` | `-0.046` | `-0.471` | `NRF1 (-1.43 / -0.88)` | `22.62` | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr10:87863344:G%3ET&m=variant&lItems=avi,section:CAGE,section:DNASE,section:CHIP_TF,section:RNA_SEQ&f=BIOSAMPLE_NAME:GM12878) |

*Splicing artifact check:* `AG2 Splice = 0.013–0.023` (non-splicing); `0` MANE 5'-UTR uATG artifacts (all 4 sit upstream of TSS `87863625`).

---

## 3. Bench-Ready Validation Protocol (Single Construct Tests All 4 VUS!)

1. **Primary Assay — `pGL4.10` Core Promoter Dual-Luciferase Reporter:**
   - Clone one **500-bp** WT *PTEN* promoter insert (`chr10:87863138–87863637`, spanning `EH38E2914737`, all 4 VUS at `87863344–87863348`, and the MANE TSS `87863625`) upstream of *Firefly* luciferase in `pGL4.10`, and introduce all 4 SNVs by site-directed mutagenesis alongside a known pathogenic *PTEN* promoter control and a `pRL-TK` *Renilla* normalization vector.
   - Assay in HEK293T and MCF-7 (or lymphoblastoid) cells in biological triplicates; optionally test reverse orientation to measure bidirectional *KLLN* impact.
2. **Direct Patient Blood / LCL ASE RT-qPCR:**
   - *PTEN* is strongly expressed in **Whole Blood (`44.81 TPM` GTEx v10; `40.27 TPM` v8)** AND **EBV-LCL (`56.11 TPM` v10; `62.45 TPM` v8)** — making carriers identified by GeneDx or Ambry Genetics immediately testable via peripheral blood RNA ASE RT-qPCR (`+RNAinsight` / standard PAXgene blood RNA) without needing tissue biopsy.

### Verified Cloning Primers (GRCh38, Pre-ATG, Salt-Adjusted GC `Tm`, Offline-Verified by `./verify.sh`)
- **Forward (`5'->3'`):** `CACTGCTCAACGCACCCATCTCAG` (`chr10:87863138`, 24 nt, `GC = 58.3%`, `Tm = 60.8 °C`)
- **Reverse (`5'->3'`):** `GAGAGGAGAGAACTGAGCGCAGTC` (`chr10:87863637`, 24 nt, `GC = 58.3%`, `Tm = 60.8 °C`, `ΔTm = 0.0 °C`)
- **Amplicon:** **500 bp** (`chr10:87863138–87863637`, `+` strand sense orientation, covers all 4 *PTEN* VUS + MANE TSS `87863625`, terminates **833 bp upstream** of native CDS `ATG` `87864470` with `0` post-TSS internal ATGs).
