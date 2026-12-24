# Species Gap

This repository supports research into the causes of discrepancies between animal experiments and human clinical outcomes and the development of a platform for predicting interspecies differences.

Analysis code is R. Comments, README files, and folder names are English.

## Setup

1. Install [Miniforge](https://github.com/conda-forge/miniforge) (conda + mamba, conda-forge by default).
2. From the repository root:

```text
mamba env create -f environment.yml
mamba activate species-gap
```

`environment.yml` is the shared package list. Recreate the same R version, database packages, ggplot2, arrow (Parquet), and openssl (checksums) on another machine with that file. Do not use `.env` for packages.

## Research Objectives

- Build a dataset of interspecies discrepancies from clinical and drug data.
- Analyze interspecies differences in protein structure.
- Analyze differences in genomic context and gene regulatory networks.
- Validate the results through experiments and retrospective clinical case studies.
- Develop an R Shiny web application for exploring the results.

## Data Sources and Licences

This project produces no primary data. Every score and table is derived from public
databases and public regulatory documents. [`DATA_SOURCES.md`](DATA_SOURCES.md) lists
each source, the exact version used, and the licence or terms stated by its provider.
Downloaded files are not committed; each dated folder under `data/raw/` carries a
`manifest.tsv` with size, MD5, source URL, and download time.

## Repository Structure

```text
species-gap/
├─ environment.yml     # mamba env (R, ChEMBL, Open Targets, ggplot2)
├─ DATA_SOURCES.md     # Source databases, versions, and licences
├─ data/
│  ├─ raw/             # Downloaded source data
│  └─ processed/       # Processed data for analysis
├─ analysis/
│  ├─ app_data/       # Builds the Shiny app data (web/data); run order in its README
│  ├─ target_mining/
│  │  ├─ 02_chembl/    # ChEMBL probe and extract
│  │  └─ 03_opentargets/ # Open Targets download, checksum, and row counts
│  ├─ structural_gap/
│  ├─ genomic_context/
│  ├─ network_gap/
│  └─ validation/
├─ web/                # R Shiny web application (reads web/data/rank.rds and shows it)
└─ outputs/            # Figures, reports, manuscripts, and releases
```
