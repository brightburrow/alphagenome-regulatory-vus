# Third-Party Notices, Data Provenance, and Research-Use Restrictions

## Strict Clinical & Translational Research Framing

All variant predictions, CAGE/RNA-seq expression deltas, ChIP-seq transcription factor
binding deltas, DNase/ATAC accessibility deltas, polyadenylation scores, dual-luciferase
promoter/3'-UTR cloning primers, and blood/LCL allele-specific expression (ASE) assay
plans in this repository are **computational molecular/functional hypotheses generated
exclusively for non-commercial biomedical research and experimental laboratory
prioritization**. Nothing in this repository constitutes medical advice, clinical variant
classification, diagnostic testing, or therapeutic recommendation. Every candidate
variant requires independent wet-lab functional validation (e.g., dual-luciferase
promoter/3'-UTR reporter assay or patient-derived blood/LCL ASE RT-qPCR) and formal
clinical curation (e.g., ClinGen VCEP / ACMG-AMP guidelines) before any clinical
interpretation.

## Upstream Models & Public Databases

1. **AlphaGenome (`alphagenome` Python SDK v2) & AlphaGenome Atlas (AVI)**
   - **Restriction:** **Non-commercial research use only**; outputs may not be used to
     train competing machine-learning models.
   - Terms of Use: https://alphagenome.google/terms
   - Atlas Portal: https://deepmind.google.com/science/alphagenome/atlas
   - References: Avsec et al., *Nature* (2026), DOI `10.1038/s41586-025-10014-0`;
     Cheng et al., *medRxiv* (2026), DOI `10.64898/2026.09.16.26363192`;
     Gayoso et al., *bioRxiv* (2026), DOI `10.64898/2026.11.11.765857`.
2. **GENCODE v46 / EMBL-EBI & Ensembl REST API**
   - Terms of Use: https://www.ebi.ac.uk/about/terms-of-use
   - MANE Select v1.x canonical transcripts (Morales et al., *Nature* 2022,
     DOI `10.1038/s41586-022-04558-8`).
3. **ClinVar (NCBI)**
   - Snapshot: `variant_summary.txt.gz` (`Last-Modified: Mon, 21 Dec 2026 14:04:30 GMT`,
     SHA-256 `7b4da8d74cd17ae08ea0d03d145b98116afdb540c48df309022e7392c58fe9b2`).
   - Terms: https://www.ncbi.nlm.nih.gov/home/about/policies/
4. **MaveDB / Kircher et al. (2019) Saturation Mutagenesis MPRA**
   - Source: Kircher et al., *Nature Communications* (2019), DOI `10.1038/s41467-019-11526-w`
     (*LDLR*, *HBB*, *F9*, *TERT* regulatory saturation mutagenesis assays).
5. **gnomAD v4 (Broad Institute)**
   - Terms (ODC Open Database License / CC0): https://gnomad.broadinstitute.org/terms
   - Reference: Chen et al., *Nature* (2023), DOI `10.1038/s41586-023-06045-0`.
6. **ENCODE Registry of Candidate cis-Regulatory Elements (cCREs / SCREEN)**
   - Terms: https://www.encodeproject.org/help/citing-encode/
   - Reference: ENCODE Project Consortium, *Nature* (2020), DOI `10.1038/s41586-020-2493-4`.
7. **GTEx Portal API v2 (`gtex_v10` / GENCODE v39 and `gtex_v8` / GENCODE v26)**
   - Terms of Use: https://gtexportal.org/home/license
   - Reference: GTEx Consortium, *Science* (2020), DOI `10.1126/science.aaz1776`.
8. **UCSC Genome Browser REST API (`hg38` DNA sequences & conservation tracks)**
   - Terms: https://genome.ucsc.edu/conditions.html
9. **Literature & Prior-Art Audit Databases**
   - NCBI PubMed, Europe PMC, OpenAlex, CrossRef, Zenodo, bioRxiv/medRxiv.
