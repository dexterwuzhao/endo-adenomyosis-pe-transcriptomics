# Endometriosis, Adenomyosis, and Pre-eclampsia: 15-Cohort Transcriptomic Evaluation

Reproducible analysis code, session metadata, and summary tables for:

> **Endometriosis and adenomyosis do not share a non-pregnant endometrial or myometrial transcriptomic signature with pre-eclampsia: a 15-cohort analysis**

## Repository Structure

```text
.
├── README.md                  # Reproducibility guide & cohort accession overview
├── LICENSE                    # MIT Licence for analysis code
├── .gitignore                 # Excludes large raw datasets and local cache files
├── DATA_ACCESSIONS.csv        # Public accessions, URLs, and metadata for all 15 cohorts
├── SESSION_INFO.txt           # Frozen R (v4.6.2) & Bioconductor package versions
├── scripts/                   # Complete modular R & Python analysis pipeline (25 scripts)
│   ├── 00_setup_env.R                               # R/Bioconductor environment verification
│   ├── fast_range_dl.py                             # Integrity-checked HTTP Range downloader
│   ├── 01_download_E_MTAB_14039.py                  # Download E-MTAB-14039 snRNA-seq libraries
│   ├── 01_qc_and_annotate_E_MTAB_14039.R            # Initial QC & cell annotation (E-MTAB-14039)
│   ├── 01b_qc_per_donor_E_MTAB_14039.R              # Per-donor scDblFinder QC (14 libraries)
│   ├── 02_bulk_anchor_qc_and_bridge.R               # Bulk endometriosis/PE anchor QC & modelling
│   ├── 02_endo_snRNA_integrate_and_bridge_PE.R      # Harmony integration & initial PE bridging
│   ├── 02b_head_to_head_endo_vs_adeno_pe.R          # Head-to-head endometriosis vs adenomyosis/PE
│   ├── 03_singlecell_to_singlecell_bridge.R         # Single-cell cross-lineage bridge analysis
│   ├── 03b_full14_donor_verdict.R                   # Full 14-library donor-level evaluation
│   ├── 03c_qc_ischemia_dedup_audit.R                # Donor deduplication (FX1158=FX1223) & HSP/ambient audit
│   ├── 03d_master_truth_matrix.R                    # Secretory-phase clock & HSP-adjusted concordance matrix
│   ├── 04_pe_decidua_scrna_qc.R                     # Yang 2023 PE maternal decidua scRNA-seq QC
│   ├── 04b_pe_decidua_annotate_pseudobulk.R         # Yang 2023 maternal annotation, propeller & pseudobulk DE
│   ├── 04c_pe_decidua_crosscheck_with_bulk.R        # Cross-check PE decidua lineages with bulk PE cohorts
│   ├── 04_scout_routeB_datasets.py                  # Adenomyosis/DIE cohort metadata screening
│   ├── 04b_routeB_complete_benchmark.R              # Adenomyosis cohorts (GSE78851/185392/190580/244236)
│   ├── 04c_audit_GSE244236_signal.R                 # GSE244236 low-depth library & B7–B11 differentiation audit
│   ├── 05_master_13cohort_audit_synthesis.R         # Unified 15-cohort matrix, diagnostics & FGSEA modules
│   ├── 06_generate_publication_figures.R            # Initial publication figure suite (Figures 1–6)
│   ├── 07_second_pass_qc_and_twohit_analysis.R      # 13-donor propeller, 1,000x Freedman–Lane, focal GSEA & receptors
│   ├── 07a_verify_references.py                     # Automated NCBI PubMed reference verification
│   ├── 07b_verify_refs2.py                          # Extended GEO & literature metadata verification
│   ├── 08_update_figures_and_fig7.R                 # Updated Figures 1, 3, 4, 6 & Figure 7 generation
│   └── 08b_polish_figure_medical_terminology.R      # Final journal-style Figures 2, 3, 4 & 7
└── tables/                    # Final Supplementary Tables S1–S6 & donor-level summary outputs
    ├── Supplementary_Table_S1.csv
    ├── Supplementary_Table_S2.csv
    ├── Supplementary_Table_S3.csv
    ├── Supplementary_Table_S4.csv
    ├── Supplementary_Table_S5.csv
    ├── Supplementary_Table_S6.csv
    ├── Table2_Eight_Confounders_Before_After_Audit.csv
    ├── E_MTAB_14039_13unique_propeller.csv
    └── Yang2023_propeller_maternal_clean7.csv
```

## Public Data Accessions

Raw data are **not** redistributed in this repository; all 15 human datasets are publicly downloadable from their original repositories (see `DATA_ACCESSIONS.csv` for direct links):

- **Endometriosis:** `E-MTAB-14039` (ArrayExpress/BioStudies), `GSE51981`, `GSE6364`, `GSE130435`
- **Adenomyosis / DIE:** `GSE78851`, `GSE185392`, `GSE190580`, `GSE193928`, `GSE244236`
- **Pre-eclampsia:** `GSE172381`, `GSE60438`, `GSE94643`, `GSE203507`, `GSE75010`, and `Yang 2023` maternal decidua (*Front Immunol* 2023;14:1142273)

## Reproduction Notes

1. Clone this repository and run all commands from the repository root (all scripts default to relative root `.`; optionally override via environment variable `ENDO_PE_PROJ=/path/to/project`).
2. Install R (v4.6.2) and the package versions recorded in `SESSION_INFO.txt` (`scripts/00_setup_env.R`).
3. Download public datasets listed in `DATA_ACCESSIONS.csv` into `data/raw/<ACCESSION>/`.
4. Execute the numbered pipeline scripts sequentially (`set.seed(20261211)`) to reproduce `results/figures/` (`Figure 1`–`Figure 7`) and `results/tables/` (`Supplementary Tables S1`–`S6`).

## Licence

Analysis code is released under the MIT Licence (`LICENSE`). Original public datasets remain subject to the terms of their respective repositories.
