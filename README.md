# Calibrated AlphaGenome 2 Prioritization of 17 Never-Assayed Non-Splicing Cis-Regulatory VUS Across 7 Dosage-Sensitive Clinical Genes

**BrightBurrow Labs** | `research@brightburrowlabs.com` | https://brightburrowlabs.com  
**Zenodo Concept DOI:** [`10.5281/zenodo.25672218`](https://doi.org/10.5281/zenodo.25672218) | **Companion Cryptic-Splice Study (`D01`):** [`10.5281/zenodo.25668296`](https://doi.org/10.5281/zenodo.25668296)

> **Non-Commercial Research & Clinical Safety Notice:** All AlphaGenome 2 predictions,
> precomputed AlphaGenome Atlas scores, ENCODE cCRE annotations, dual-luciferase cloning
> primers, and blood/LCL allele-specific expression (ASE) assay protocols in this
> repository are **computational molecular/functional hypotheses generated strictly for
> non-commercial biomedical research prioritization** (AlphaGenome Terms of Use:
> https://alphagenome.google/terms). Nothing in this repository constitutes clinical
> variant classification, diagnostic advice, or medical recommendation. Every candidate
> requires independent wet-lab functional validation and formal ClinGen VCEP / ACMG-AMP
> curation prior to any clinical use.

---

## Executive Summary

While non-canonical splicing variants are increasingly resolved by deep learning and RNA
assays, **non-splicing cis-regulatory Variants of Uncertain Significance (VUS)**—including
core-promoter transcription factor (TF) binding-site disruptions, 3'-UTR canonical
polyadenylation signal (PAS) mutations, and enhancer perturbations—remain a major clinical
blind spot. Recent 2026 studies established essential baselines for AlphaGenome on
regulatory benchmarks, including Spielmann et al. (`10.21203/rs.3.rs-11719218/v1`), who
demonstrated that synthetic promoter disruptions collapse predicted `CAGE` while
frequently uncoupling from gene-body `RNA_SEQ`; Pritchard et al.
(`10.64898/2026.12.06.771727`) on distal enhancer–promoter benchmarking; Babazade et al.
(`10.64898/2026.10.21.760715`) and Miranda et al. (`10.5281/zenodo.23790409`) on ACMG
PP3/BP4 calibration of aggregate AlphaGenome Variant Impact (`AVI`); and Qu & Hakonarson
(`10.64898/2026.09.26.754650`), who showed that uncalibrated global `AVI_QUANTILE`
cutoffs flag 45.4% of ClinVar VUS (see [`PRIOR_ART.md`](./PRIOR_ART.md) for verbatim
quotes and scope boundaries).

We do **not** claim priority on benchmarking AlphaGenome or aggregate `AVI` broadly.
Instead, this study delivers two narrow, reproducible translational contributions:

1. **Modality-Dissected Empirical Calibration & Clinical Validation of `CAGE`-vs-`RNA_SEQ` Uncoupling:**
   Across `594` mechanistically stratified ClinVar GRCh38 non-splicing controls (`244`
   scored live on observed-tissue AlphaGenome 2 `v2` across 9 modalities) plus `3,196`
   variants from the Kircher et al. (2019) 4-promoter saturation mutagenesis MPRA (*LDLR*,
   *HBB*, *F9*, *TERT*), we demonstrate:
   - **Promoters & Enhancers (Suite 1A, `61` P/LP vs. `75` `>=2*` Benign 5'-UTR):** Live
     AlphaGenome 2 `RNA_SEQ_gene` (`AUROC = 0.9355 [0.8865–0.9744]`, `Sens@95%Sp = 75.4%`),
     `CAGE` (`0.9099 [0.8581–0.9560]`), `CHIP_HISTONE` (`0.9054`), and `CHIP_TF`
     (`0.8658`) substantially outperform aggregate `Atlas_AVI_Phred` (`0.8262`; `0.8110` on
     full-594) and `Cactus 241-way` conservation (`0.6887`, `Sens@95%Sp = 18.0%`).
   - **3'-UTR Polyadenylation Signals (Suite 1B, `14` P/LP vs. `75`/`250` Benign 3'-UTR):**
     Live AG2 `v2` `RNA_SEQ_gene` achieves **`AUROC = 0.9629 [0.8777–1.0000]`** and
     **`92.9%` Sens@95%Sp** (`13/14`, **`110×`** median enrichment over benign controls),
     while deconvolved full-594 `Atlas_fi_RNA_SEQ` reaches **`AUROC = 0.9963`**
     (`100.0%` Sens@95%Sp, `14/14`).
   - **Mechanistic Specificity Negative Control (Suite 1C, `19` Translational uORF & *FTL* IRE P/LP):**
     Seven of nine live AG2 `v2` tracks (`RNA_SEQ_gene`, `CHIP_HISTONE`, `CHIP_TF`, `ATAC`,
     `DNASE`, `POLYADENYLATION`, `METHYLATION`) and deconvolved `Atlas_fi_reg_tx_sum`,
     `Atlas_fi_RNA_SEQ`, and `Atlas_fi_CAGE` score **`0.0%` Sens@95%Sp**, whereas aggregate
     `Atlas_AVI_Phred` falsely fires on **`68.4%`** (`AUROC = 0.9286` on full-594) driven
     by conservation (`Cactus AUROC = 0.9461`).
   - **Kircher 2019 4-Promoter MPRA (`N = 3,196`) & Clinical Spielmann Diagnostic:**
     `Atlas_fi_CAGE` leads MPRA correlation (`Spearman rho = 0.3494`), >2× stronger than
     `Atlas_fi_RNA_SEQ` (`0.1700`) and `Cactus` (`0.1518`; splicing `-0.0186`). On real
     ClinVar promoter/enhancer controls, `|AG2 CAGE|` exceeds `|AG2 RNA_SEQ|` by **`7.9×`**
     on *RB1*, **`2.9×`** on *GATA2* +9.5 kb enhancer, **`1.9×`** on *APC* Promoter 1B,
     and **`15.3–21.4×` (cluster median `17.5×`)** on our shortlisted *PTEN* `NRF1`
     cluster, while accurately calling the **positive gain-of-expression** sign (`+0.150`)
     on *ANKRD26* THC2 repressor-loss controls.
   - **Prospective Blind Validation (`5/5` *LDLR* ClinVar VUS):** Every *LDLR* promoter VUS
     passing our live AlphaGenome 2 + gnomAD v4 filter and overlapping Kircher et al.
     (2019) MPRA (**`5/5 = 100%`**; `c.-135C>A`, `c.-140C>A`, `c.-188C>T`, `c.-138T>C`,
     `c.-101T>C`) was experimentally confirmed as significant promoter loss-of-function
     (`p < 1e-5`; `4/5` severe `-2.36` to `-2.82` log2FC collapse) and was strictly
     **excluded** from our never-assayed shortlist.

2. **A Zero-Prior-Art, Ultra-Rare, Bench-Ready Shortlist of 17 Cis-Regulatory VUS Across 7 Actionable Genes:**
   Filtering `2,822` pure ClinVar regulatory VUS across 28 dosage-sensitive genes through
   modality-deconvolved triage (`249`), live AlphaGenome 2 `v2` scoring (`133`),
   direction-concordant non-splicing elitism (`59`), strict gnomAD v4 all-ancestry rarity
   (`AF < 1e-4` across *every* subpopulation; removing `18` polymorphisms → `41`), and
   multi-database + full-text XML prior-art vetting (`21` prior-art/MPRA + `3`
   tissue/non-PAS drops) yields **17 never-assayed cis-regulatory VUS across 7 genes**
   (**11/17 completely absent from gnomAD v4**; `6/17` `AC = 1–4`, max subpop
   `AF <= 8.75e-5`), unified into 3 high-yield mechanistic tiers:
   - **Tier 1A — *BRCA1* Canonical 3'-UTR `AATAAA -> AATAAT` PAS Destruction (`1` VUS):**
     `#1 BRCA1 c.*1363A>T` (`chr17:43044315:T>A`, `VCV000438907`, Quest Diagnostics,
     `AC = 1`), positioned `-20 bp` upstream of the MANE Select TES (`PolyA = 0.868`
     breast / `1.710` LCL, `RNA = -0.326 / -0.189`, `POLR2AphosphoS2/S5` loss, GTEx v10
     LCL `20.93 TPM`).
   - **Tier 1B — Convergent `NRF1` Core-Promoter Disruption Across 3 Hereditary Cancer Tumor Suppressors (`13` VUS):**
     - ***PTEN* (`4` VUS: `c.-1122C>T`, `c.-1121A>T`, `c.-1125G>C`, `c.-1125G>T`):**
       ENCODE PLS `EH38E2914737`, GM12878 LCL `NRF1` ChIP-seq `-1.43` to `-1.61`, `CAGE
       -0.70` to `-0.74`, `DNase -0.47` to `-0.57` (`15.3–21.4×`, median `17.5×` Spielmann
       `CAGE/RNA` rescue; GTEx Whole Blood `44.81`, LCL `56.11 TPM`).
     - ***MSH2* (`1` VUS: `c.-228C>T`, Ambry Genetics):** Palindromic `GCGCAGGCATGCGC`
       `NRF1` motif inside `EH38E3342607` (GM12878 LCL `NRF1 -1.26 / -0.77`, colon `CAGE
       -0.219 / RNA -0.116`, LCL `CAGE -0.255 / RNA -0.143 / DNase -0.412`, `Splice =
       0.000`, GTEx LCL `13.64–34.55 TPM`).
     - ***APC* Promoter 1B (`8` VUS: `c.-285G>C` to `c.-276C>A/G`, Labcorp/Invitae):**
       10-bp `GCGCCTGCGC` `NRF1` motif inside `EH38E3654283` sitting **`86–95 bp` upstream**
       of the classic GAPPS pathogenic `YY1` site (`c.-190G>A`), triggering a unified
       GM12878 LCL **`NRF1` loss (`-0.39` to `-0.87`) + reciprocal `YY1` gain (`+0.46` to
       `+0.78`)** and colonic mucosa/LCL transcriptional repression with `Splice = 0.000`
       (all 8 VUS + GAPPS positive control fit in one **489-bp** `pGL4.10` amplicon; GTEx
       LCL `9.40 TPM`).
   - **Tier 2 — Global-`AVI` & Conservation Blind-Spot Rescues (`3` VUS, all `ABSENT` from gnomAD v4):**
     - ***RB1* `c.-114A>G`** (`EH38E3065557`, GM12878 LCL proxy `CREB1/SP1` loss, `CAGE =
       -0.592`, `DNase = -0.449`, `AVI = 14.15` rescue; GTEx WB `7.54`, LCL `64.37 TPM`).
     - ***HBA2* `c.-157C>T`** (`CCCCGCCC` SP1/KLF4 GC-box, K562 `RNA = -0.752`,
       `CAGE = -0.611`, `Splice = 0.000`, **`AVI = 0.78`** duplication blind-spot rescue;
       GTEx WB `83,539 TPM`).
     - ***ANKRD26* `c.-106T>G`** (`EH38E2892286`, GeneDx *"not conserved"*, `AVI = 13.00`,
       K562 transcriptional **gain-of-expression** `CAGE = +0.229`, `RNA = +0.262`,
       `ChIP_TF = 0.342`; GM12878 LCL `GABPA (+0.16) / ELF1 (+0.14)` ETS gain matching THC2
       repressor-loss biology).

---

## 17 Vetted Cis-Regulatory VUS Shortlist (With Mandatory Clickable AlphaGenome Atlas Links)

| # | Gene | HGVS (MANE / Prom1B) | GRCh38 Variant | ClinVar VCV | gnomAD v4 | AG2 Tissue CAGE / RNA | AG2 LCL CAGE / DNase | Key TF / PolyA Mechanism | AVI | Atlas Link |
|---:|---|---|---|---|---|---:|---:|---|---:|---|
| 1 | *BRCA1* | `c.*1363A>T` | `chr17:43044315:T>A` | `VCV000438907` | `AC=1` (`2.5e-5`) | `+0.02 / -0.33` | `-0.02 / -0.02` | `AATAAA->AATAAT` PAS (`PolyA 0.87/1.71`) | `22.4` | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr17:43044315:T%3EA&m=variant&lItems=avi,section:RNA_SEQ,section:POLYADENYLATION&f=BIOSAMPLE_NAME:GM12878) |
| 2 | *PTEN* | `c.-1122C>T` | `chr10:87863347:C>T` | `VCV000488922` | `ABSENT` | `-0.74 / -0.05` | `-0.74 / -0.57` | `EH38E2914737` `NRF1 (-1.61/-1.02)` | `23.5` | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr10:87863347:C%3ET&m=variant&lItems=avi,section:CAGE,section:DNASE,section:CHIP_TF,section:RNA_SEQ&f=BIOSAMPLE_NAME:GM12878) |
| 3 | *PTEN* | `c.-1121A>T` | `chr10:87863348:A>T` | `VCV000234686` | `ABSENT` | `-0.73 / -0.04` | `-0.73 / -0.55` | `EH38E2914737` `NRF1 (-1.58/-1.01)` | `20.0` | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr10:87863348:A%3ET&m=variant&lItems=avi,section:CAGE,section:DNASE,section:CHIP_TF,section:RNA_SEQ&f=BIOSAMPLE_NAME:GM12878) |
| 4 | *PTEN* | `c.-1125G>C` | `chr10:87863344:G>C` | `VCV001799011` | `ABSENT` | `-0.72 / -0.03` | `-0.72 / -0.51` | `EH38E2914737` `NRF1 (-1.52/-0.95)` | `22.1` | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr10:87863344:G%3EC&m=variant&lItems=avi,section:CAGE,section:DNASE,section:CHIP_TF,section:RNA_SEQ&f=BIOSAMPLE_NAME:GM12878) |
| 5 | *PTEN* | `c.-1125G>T` | `chr10:87863344:G>T` | `VCV001799026` | `AC=1` (`8.8e-5`) | `-0.70 / -0.05` | `-0.70 / -0.47` | `EH38E2914737` `NRF1 (-1.43/-0.88)` | `22.6` | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr10:87863344:G%3ET&m=variant&lItems=avi,section:CAGE,section:DNASE,section:CHIP_TF,section:RNA_SEQ&f=BIOSAMPLE_NAME:GM12878) |
| 6 | *MSH2* | `c.-228C>T` | `chr2:47402964:C>T` | `VCV001789080` | `AC=1` (`2.5e-5`) | `-0.22 / -0.12` | `-0.26 / -0.41` | `EH38E3342607` `NRF1 (-1.26/-0.77)` | `23.9` | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr2:47402964:C%3ET&m=variant&lItems=avi,section:CAGE,section:DNASE,section:CHIP_TF,section:RNA_SEQ&f=BIOSAMPLE_NAME:GM12878) |
| 7 | *APC* | `c.-278C>A` | `chr5:112707440:C>A` | `VCV000645275` | `ABSENT` | `-0.37 / -0.11` | `-0.26 / -0.44` | Prom1B `NRF1(-0.86) / YY1(+0.66)` | `22.4` | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr5:112707440:C%3EA&m=variant&lItems=avi,section:CAGE,section:DNASE,section:CHIP_TF,section:RNA_SEQ&f=BIOSAMPLE_NAME:GM12878) |
| 8 | *APC* | `c.-283G>C` | `chr5:112707435:G>C` | `VCV001018804` | `ABSENT` | `-0.34 / -0.13` | `-0.31 / -0.59` | Prom1B `NRF1(-0.61) / YY1(+0.52)` | `17.7` | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr5:112707435:G%3EC&m=variant&lItems=avi,section:CAGE,section:DNASE,section:CHIP_TF,section:RNA_SEQ&f=BIOSAMPLE_NAME:GM12878) |
| 9 | *APC* | `c.-280T>C` | `chr5:112707438:T>C` | `VCV000537629` | `AC=1` (`4.5e-5`) | `-0.34 / -0.11` | `-0.31 / -0.43` | Prom1B `YY1(+0.72) / NRF1(-0.39)` | `16.7` | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr5:112707438:T%3EC&m=variant&lItems=avi,section:CAGE,section:DNASE,section:CHIP_TF,section:RNA_SEQ&f=BIOSAMPLE_NAME:GM12878) |
| 10 | *APC* | `c.-276C>A` | `chr5:112707442:C>A` | `VCV000469874` | `AC=4` (`5.2e-5`) | `-0.31 / -0.10` | `-0.28 / -0.46` | Prom1B `NRF1(-0.81) / YY1(+0.78)` | `18.8` | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr5:112707442:C%3EA&m=variant&lItems=avi,section:CAGE,section:DNASE,section:CHIP_TF,section:RNA_SEQ&f=BIOSAMPLE_NAME:GM12878) |
| 11 | *APC* | `c.-276C>G` | `chr5:112707442:C>G` | `VCV001044099` | `ABSENT` | `-0.30 / -0.11` | `-0.27 / -0.41` | Prom1B `YY1(+0.69) / NRF1(-0.66)` | `19.3` | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr5:112707442:C%3EG&m=variant&lItems=avi,section:CAGE,section:DNASE,section:CHIP_TF,section:RNA_SEQ&f=BIOSAMPLE_NAME:GM12878) |
| 12 | *APC* | `c.-279G>A` | `chr5:112707439:G>A` | `VCV001034937` | `AC=1` (`1.3e-5`) | `-0.30 / -0.09` | `-0.23 / -0.36` | Prom1B `NRF1(-0.87) / YY1(+0.76)` | `20.6` | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr5:112707439:G%3EA&m=variant&lItems=avi,section:CAGE,section:DNASE,section:CHIP_TF,section:RNA_SEQ&f=BIOSAMPLE_NAME:GM12878) |
| 13 | *APC* | `c.-283G>T` | `chr5:112707435:G>T` | `VCV001379550` | `ABSENT` | `-0.27 / -0.09` | `-0.23 / -0.40` | Prom1B `YY1(+0.48) / NRF1(-0.44)` | `17.0` | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr5:112707435:G%3ET&m=variant&lItems=avi,section:CAGE,section:DNASE,section:CHIP_TF,section:RNA_SEQ&f=BIOSAMPLE_NAME:GM12878) |
| 14 | *APC* | `c.-285G>C` | `chr5:112707433:G>C` | `VCV002968582` | `ABSENT` | `-0.21 / -0.08` | `-0.19 / -0.36` | Prom1B `YY1(+0.46) / NRF1(-0.39)` | `11.9` | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr5:112707433:G%3EC&m=variant&lItems=avi,section:CAGE,section:DNASE,section:CHIP_TF,section:RNA_SEQ&f=BIOSAMPLE_NAME:GM12878) |
| 15 | *RB1* | `c.-114A>G` | `chr13:48303799:A>G` | `VCV003605612` | `ABSENT` | `-0.59 / -0.14` | `-0.59 / -0.45` | `EH38E3065557` `CREB1(-0.44)/SP1(-0.30)` | **`14.2`** | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr13:48303799:A%3EG&m=variant&lItems=avi,section:CAGE,section:DNASE,section:CHIP_TF,section:RNA_SEQ&f=BIOSAMPLE_NAME:GM12878) |
| 16 | *HBA2* | `c.-157C>T` | `chr16:172756:C>T` | `VCV002775407` | `ABSENT` | `-0.61 / -0.75` | `-0.28 / -0.06` | `CCCCGCCC` SP1/KLF4 GC-box (K562) | **`0.8`** | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr16:172756:C%3ET&m=variant&lItems=avi,section:CAGE,section:DNASE,section:CHIP_TF,section:RNA_SEQ&f=BIOSAMPLE_NAME:K562) |
| 17 | *ANKRD26* | `c.-106T>G` | `chr10:27100432:A>C` | `VCV003359291` | `ABSENT` | `+0.23 / +0.26` | `-0.10 / +0.13` | `EH38E2892286` ETS (`GABPA/ELF1`) gain | **`13.0`** | [Atlas](https://deepmind.google.com/science/alphagenome/atlas?q=chr10:27100432:A%3EC&m=variant&lItems=avi,section:CAGE,section:DNASE,section:CHIP_TF,section:RNA_SEQ&f=BIOSAMPLE_NAME:K562) |

---

## Deterministic Offline Reproduction (`./verify.sh`)

Every calibration statistic, bootstrap 95% confidence interval, Spielmann `CAGE`/`RNA`
ratio, GRCh38 reference base, motif assertion, gnomAD v4 rarity check, GTEx expression
join, dual-luciferase cloning primer pair, AlphaGenome Atlas deep-link, publication
figure, and SHA-256 digest reproduces deterministically offline with zero API keys:

```bash
./verify.sh
```

### Repository Structure
- [`data/`](./data/) — Frozen ClinVar (`n=594`) and Kircher MPRA (`n=3,196`) calibration
  parquets, `calibration_summary.tsv`, `spielmann_cage_vs_rna_diagnostic.tsv`,
  `prospective_ldlr_mpra_validation.tsv`, `vetted_shortlist_17.tsv`,
  `bench_validation_specs_17.json`, `shortlist_17_local_ref_windows.json`,
  `gtex_v10_v8_expression.tsv`, `attrition_funnel.json`, and `fig3_crown_jewel_tracks.json`.
- [`scripts/`](./scripts/) — Offline deterministic verification and figure generators
  (`recompute_calibration.py`, `verify_shortlist_integrity.py`, `generate_figures.py`).
- [`dossiers/`](./dossiers/) — Five bench-ready 1-page gene dossiers with strictly pre-ATG
  dual-luciferase cloning primers (salt-adjusted GC `dTm <= 0.6 °C`) and blood/LCL ASE
  RT-qPCR protocols.
- [`figures/`](./figures/) — 300 DPI PNG and vector PDF publication figures (`fig1–fig3`).
- [`paper/`](./paper/) — LaTeX manuscript (`main.tex`), CrossRef/Zenodo-verified
  bibliography (`refs.bib`), and compiled PDF (`main.pdf`).
- [`PRIOR_ART.md`](./PRIOR_ART.md) — Pre-work competition and prior-art audit with
  verbatim quotes and UTC timestamps.
- [`THIRD_PARTY_NOTICES.md`](./THIRD_PARTY_NOTICES.md) & [`LICENSE`](./LICENSE) — MIT
  license for code/scripts and strict upstream data/model provenance notices.
- [`SHA256SUMS.txt`](./SHA256SUMS.txt) — Cryptographic manifest verified by `./verify.sh`.
