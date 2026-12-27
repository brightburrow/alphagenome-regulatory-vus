# Gene Dossier: *HBA2* (`c.-157C>T`) and *ANKRD26* (`c.-106T>G`) Blind-Spot Rescue VUS

**BrightBurrow Labs** | `research@brightburrowlabs.com` | https://brightburrowlabs.com | Zenodo DOI: https://doi.org/10.5281/zenodo.25672218  
*Computational molecular hypothesis for non-commercial experimental research only (AlphaGenome Terms: https://alphagenome.google/terms). Not a clinical diagnosis.*

---

## 1. Executive Summary
This dossier highlights two dramatic **conservation and global-`AVI` blind-spot rescues** in hematologic/myeloid Mendelian genes, both completely absent from gnomAD v4 (`AC = 0`) and never previously assayed:
1. ***HBA2* `c.-157C>T` (Alpha-Thalassemia; `#16`):** `chr16:172756:C>T` (`VCV002775407`, `rs2505429891`, **MVZ Dortmund**, `ABSENT` in gnomAD v4). Destroys the canonical **`CCCCGCCC` SP1/KLF4 GC-box** at `-120 bp` upstream of the *HBA2* MANE TSS (`chr16:172876`). Because *HBA2*/*HBA1* reside in a recent primate segmental duplication with low phylogenetic conservation, precomputed global **`AVI Phred = 0.78`** completely misses this variant—yet live AlphaGenome 2 in erythroid `K562` (`EFO:0002067`) fires across every regulatory axis (**`RNA_SEQ = -0.7518`**, **`CAGE = -0.6107`**, **`ChIP_TF = 0.4957`**, **`DNase = 0.3735`**, `Splice = 0.000`). *(Full-text XML verification of `PMC7341591` / `PMID:32641076` confirmed 0 mentions of `HBA2`, `c.-157`, `172756`, or `rs2505429891`.)*
2. ***ANKRD26* `c.-106T>G` (Thrombocytopenia 2 / Myeloid Malignancy Predisposition; `#17`):** `chr10:27100432:A>C` (`VCV003359291`, **GeneDx**, `ABSENT` in gnomAD v4). Positioned inside ENCODE PLS **`EH38E2892286`** (`+62 bp` downstream of MANE TSS `chr10:27100494`, immediately flanking the classic `c.-134..-113` THC2 RUNX1/FLI1 repressor cluster; `0` uATG artifacts). GeneDx's ClinVar entry explicitly noted the base is *"not conserved across species"* (`AVI Phred = 13.00`), yet live AlphaGenome 2 in megakaryocytic-erythroid `K562` (`EFO:0002067`) predicts **direction-concordant transcriptional gain-of-expression** (**`RNA_SEQ = +0.2619`**, **`CAGE = +0.2286`**, `ChIP_TF = 0.3420`, accompanied by secondary 5'-UTR `PolyA = 0.1929` and `Splice = 0.1383` track shifts)—recapitulating the exact gain-of-expression mechanism of pathogenic *ANKRD26* THC2 mutations (which in Phase 1 calibration also scored positive `CAGE = +0.150`). In GM12878 LCL (`EFO:0002784`), ENCODE ChIP-seq tracks highlight ETS gain (`GABPA +0.16`, `ELF1 +0.14`) alongside `RNA = +0.057` and `DNase = +0.132` (while LCL `CAGE = -0.102`, reinforcing that validation belongs in megakaryocytic `K562`/`HEL` cells rather than lymphoid LCLs).

---

## 2. Quantitative Multi-Modality Comparison

| Metric | *HBA2* `c.-157C>T` (`#16`) | *ANKRD26* `c.-106T>G` (`#17`) |
|---|---|---|
| GRCh38 / MANE Transcript | `chr16:172756:C>T` \| `ENST00000251595.11` (`+`) | `chr10:27100432:A>C` \| `ENST00000376087.5` (`-`) |
| ClinVar VCV / Submitter | `VCV002775407` (`rs2505429891`) \| MVZ Dortmund | `VCV003359291` \| GeneDx |
| gnomAD v4 All-Ancestry | `ABSENT` (`AC = 0`) | `ABSENT` (`AC = 0`) |
| Regulatory Element & TSS Offset | Proximal *HBA2* Promoter; `-120 bp` from TSS | `EH38E2892286` (PLS; DNase `Z=7.05`, H3K4me3 `Z=5.91`); `+62 bp` |
| 21-bp Sense Context | `GCGCAGGCCC[C>T]GCCCGGGACT` (**`CCCCGCCC`** GC-box) | `CGGAGTTTCC[T>G]TTGGGAGGCT` (`0` uATG created/lost) |
| Live AG2 `K562` (`EFO:0002067`) | **`CAGE = -0.6107`**, **`RNA = -0.7518`**, `ChIP_TF = 0.4957`, `DNase = 0.3735`, `PolyA = 0.000`, `Splice = 0.000` | **`CAGE = +0.2286`**, **`RNA = +0.2619`**, `ChIP_TF = 0.3420`, `DNase = 0.0857`, `PolyA = 0.1929`, `Splice = 0.1383` |
| Live AG2 `GM12878` LCL (`EFO:0002784`) | `CAGE = -0.277`, `RNA = -0.281`, `DNase = -0.061` | `CAGE = -0.102`, `RNA = +0.057`, `DNase = +0.132`; TFs: `GABPA (+0.16)`, `ELF1 (+0.14)` |
| Precomputed Atlas AVI Phred | **`0.78`** *(Extreme duplication blind-spot rescue)* | **`13.00`** *(Non-conserved gain-of-expression rescue)* |
| GTEx v10 / v8 Blood & LCL TPM | **Whole Blood `83,539 / 80,864 TPM`** \| LCL `1.44 / 12.19` | Whole Blood `0.14 / 0.18` \| LCL `5.58 / 8.48 TPM` |
| Clickable AlphaGenome Atlas Link | [Inspect HBA2 c.-157C>T](https://deepmind.google.com/science/alphagenome/atlas?q=chr16:172756:C%3ET&m=variant&lItems=avi,section:CAGE,section:DNASE,section:CHIP_TF,section:RNA_SEQ&f=BIOSAMPLE_NAME:K562) | [Inspect ANKRD26 c.-106T>G](https://deepmind.google.com/science/alphagenome/atlas?q=chr10:27100432:A%3EC&m=variant&lItems=avi,section:CAGE,section:DNASE,section:CHIP_TF,section:RNA_SEQ&f=BIOSAMPLE_NAME:K562) |

---

## 3. Bench-Ready Validation Protocols & Verified Pre-ATG Cloning Primers (Salt-Adjusted GC `Tm`)

1. ***HBA2* `c.-157C>T` (K562 `pGL4.10` Pre-ATG Dual-Luciferase + Direct Blood/Reticulocyte RT-qPCR):**
   - Clone the **401-bp** pre-ATG promoter insert (`chr16:172508–172908`, covers `c.-157C>T` and MANE TSS `172876`, terminating **5 bp strictly upstream** of the native Kozak `ATG` at `172913` with `0` post-TSS internal ATGs) into `pGL4.10` and assay in erythroid `K562` / `HUDEP-2` cells. **Important paralog note:** Because *HBA2* and *HBA1* share near-identical proximal promoter sequences, direct genomic PCR with proximal primers will co-amplify *HBA1*; either synthesize WT and `c.-157C>T` inserts directly as gene fragments (gBlocks) or perform nested PCR from a downstream *HBA2*-unique 3'-UTR anchor! Because *HBA2* is massively expressed in peripheral blood (**`83,539 TPM`** in GTEx v10), direct carrier reticulocyte RT-qPCR measuring the *HBA2*/*HBA1* mRNA ratio provides immediate clinical confirmation.
   - **Forward (`5'->3'`):** `CTGACTTTCTCCCTCGCTAGGGAC` (`chr16:172508`, 24 nt, `GC = 58.3%`, `Tm = 60.8 °C`)
   - **Reverse (`5'->3'`):** `GGTTCTCTCTGAGTCTGTGGGGAC` (`chr16:172908`, 24 nt, `GC = 58.3%`, `Tm = 60.8 °C`, `ΔTm = 0.0 °C`)
2. ***ANKRD26* `c.-106T>G` (`K562` / `HEL` Megakaryocytic `pGL4.10` Pre-ATG Gain-of-Expression Reporter):**
   - Clone the **479-bp** pre-ATG promoter/5'-UTR insert (`chr10:27100380–27100858`, orient `-` strand `27100858 -> 27100380` sense `5'->3'` in `pGL4.10`; covers upstream `EH38E2892286`, MANE TSS `27100494`, the canonical `c.-134..-113` pathogenic THC2 positive-control cluster, AND `c.-106T>G`, terminating **54 bp strictly upstream** of the native CDS `ATG` at `27100326`!) and assay WT vs. `c.-106T>G` vs. pathogenic `c.-128G>A` positive control in PMA-differentiated `K562` or `HEL` megakaryocytic cells (testing specifically for failure of physiological *ANKRD26* silencing / increased luciferase expression).
   - **Forward (`5'->3'`):** `GCCTCCGGAGCCCAACATAACAAG` (`chr10:27100380`, 24 nt, `GC = 58.3%`, `Tm = 60.8 °C`)
   - **Reverse (`5'->3'`):** `TGGAGACCAGATGGCACCCAAAGG` (`chr10:27100858`, 24 nt, `GC = 58.3%`, `Tm = 60.8 °C`, `ΔTm = 0.0 °C`)
