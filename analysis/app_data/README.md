# app_data

Scripts that build the data of the MINDGap Shiny app. The app (`web/app.R`)
only reads `web/data/rank.rds` and shows it; everything in that file is
computed here (decided 2026-12-24).

Run every command from the repository root, in the `species-gap` environment
(see the main [README](../../README.md)). The scripts read source data from
`data/` of this repository. To keep the data somewhere else, set the
environment variable `SPECIES_GAP_DATA` to that folder (for example in
`~/.Renviron`); it must have the same `raw/` and `processed/` layout.

## 1. Source data

Each dated folder under `data/raw/` has a `manifest.tsv` with size, checksum,
source URL and download time. Do not edit files under `data/raw/`.

| Folder | Content | How to get it |
|---|---|---|
| `raw/opentargets/20261217` | Open Targets 26.12 (ranking table) | `OPEN_TARGETS_RELEASE=26.12 OPEN_TARGETS_DEST=data/raw/opentargets/20261217 mamba run -n species-gap Rscript analysis/target_mining/03_opentargets/02_extract.R` |
| `raw/opentargets/20261125` | Open Targets 26.09 (explanation data, ICD, miRNA) | `OPEN_TARGETS_DEST=data/raw/opentargets/20261125 mamba run -n species-gap Rscript analysis/target_mining/03_opentargets/02_extract.R` |
| `raw/aact/snapshot_20261101` | AACT snapshot of 2026-11-01 (trial end dates, MeSH terms of trials) | **No script in this repository yet.** |
| `raw/mesh/20261212` | NLM MeSH 2026 (`desc2026.gz`, `supp2026.gz`) | **No script yet.** The URLs are in the folder's `manifest.tsv`. |
| `raw/uniprot/20261201`, `raw/ensembl/20261201` | UniProt Swiss-Prot sequences (human, mouse); Ensembl gene positions and gene-UniProt tables | `download_extra.R` |
| `raw/ensembl/20261211` | Ensembl 116 canonical proteins for targets without a Swiss-Prot sequence | **No script yet.** |
| `raw/ensembl/20261130` | Ensembl 116 human-mouse orthologs | `002_mouse_orthologs.R` (also builds the table below) |
| `raw/who_icd11/20261205` | WHO ICD-11 MMS Simple Tabulation | `download_icd11.R` |
| `raw/mirbase/20261202` | miRBase mature miRNA sequences | `download_mirbase.R` |
| `processed/structural_gap` | M2 binding-pocket scores (not read while M2 is left empty) | [`analysis/structural_gap`](../structural_gap/README.md) |
| `processed/pubmed_mouse`, `processed/ctgov_protocols` | Mouse verdicts (optional) | Tools not in this repository. Without them both verdict columns read "Not judged". |

Download scripts skip a file that is already there. `download_extra.R` asks
`www.ensembl.org`, which always serves the newest Ensembl release; the files of
2026-12-01 came from release 116.

## 2. Build

| Order | Command | Reads | Writes |
|---|---|---|---|
| 1 | `python3 analysis/app_data/prepare_mesh_terms.py` | MeSH 2026 | `processed/mesh/mesh2026_terms.tsv` |
| 2 | `mamba run -n species-gap Rscript analysis/app_data/prepare_rank_data.R` | Open Targets 26.12, AACT, MeSH terms, `tables/`, mouse verdicts (optional) | `web/data/rank.rds` (about 9 minutes) |
| 3 | `mamba run -n species-gap Rscript analysis/app_data/002_mouse_orthologs.R` | Ensembl 116 orthologs | `processed/ensembl_orthologs/002_human_mouse_identity.tsv` |
| 4 | `mamba run -n species-gap Rscript analysis/app_data/prepare_mirna.R` | Open Targets 26.09, miRBase, orthologs | `web/data/mirna.rds` |
| 5 | `mamba run -n species-gap Rscript analysis/app_data/prepare_evidence.R` | `web/data/rank.rds`, Open Targets 26.09, UniProt, Ensembl, orthologs | `web/data/evidence.rds` |
| 6 | `mamba run -n species-gap Rscript analysis/app_data/prepare_m1_grantham.R` | `web/data/evidence.rds`, UniProt, Ensembl, `align.R` | `web/data/m1_grantham.rds` |
| 7 | `mamba run -n species-gap Rscript analysis/app_data/prepare_icd.R` | `web/data/rank.rds`, Open Targets 26.09, ICD-11 | `web/data/icd.rds` |

`salt_to_parent.R` is used by step 2 (salt forms merged into the parent drug).
The files in `tables/` are hand-made lists read by step 2; each one explains
its rules at the top. `align.R` (sequence alignment) is used by step 6.

Step 2 is all the app needs. It builds the human clinical outcomes and every
column the app shows, including the disease groups, the cancer column, the
drug-approved column and the drug-disease table (the app computed these four
itself until 2026-12-24). For now M1-M4, the combined score and the M2
evidence in `rank.rds` are left empty (decided 2026-12-24).

Steps 3-7 build the data of the former score pop-ups and of M1 (`mirna.rds`,
`evidence.rds`, `m1_grantham.rds`, `icd.rds`). Since 2026-12-24 the app does
not read them. They stay in `web/data/` for now; where they go is decided when
the explanations are redone.

### Order of the steps

Step 2 reads no file of `web/data/`, so the steps can run in the order above
from an empty `web/data/`. Steps 5 and 7 and the M2 pairs
(`analysis/structural_gap/00_pairs.R`) read `rank.rds`, but only its drug,
target, disease and drug type columns.

What has been checked:

- 2026-12-24: from an empty `web/`, step 2 gives the same 121,321 rows as the
  `rank.rds` of 2026-12-23, which still had the scores. The other 26 columns,
  the trial reports, the list of approved drugs and the row counts of each
  filter are identical. The score columns are empty and the M2 evidence has
  no rows.
- 2026-12-24, app that only reads `rank.rds`: the columns that step 2 now makes
  (disease groups, cancer, drug approved, "Not eligible" verdicts, the
  drug-disease table and the outcomes per drug) are identical to what the
  previous app computed itself, also on the 2026-12-23 table that still had
  scores. With only `rank.rds` in `web/data/`, the app shows the same counts and
  rows as the previous app (default filters, both table units, a disease
  search, all filters off, row details).
- 2026-12-23: steps 1, 3, 4 and 6 give files identical to the existing ones.

## Known gaps

- `evidence.rds`, `m1_grantham.rds` and `icd.rds` were built from the
  Open Targets 26.09 table. The 26.12 ranking table has 410 targets and 600
  diseases that are not in them.
- With the current `rank.rds`, step 7 stops: 96 of its diseases are not in the
  Open Targets 26.09 disease table.
- `analysis/structural_gap/00_pairs.R` looks for the app data in an old
  personal folder by default. Set `MINDGAP_APP_DATA=web/data`.
- `align.R` here and `analysis/structural_gap/align.R` hold the same code (only
  the comments differ).

## Follow one drug

`step_by_step.R` follows one drug through the steps of `prepare_rank_data.R`,
one short line at a time, and compares the result with `web/data/rank.rds`.
Open it in R and run it line by line. It does not use `SPECIES_GAP_DATA`:
set `data_dir` near the top to your data folder. Its last lines compare M1, M2
and the combined score with `rank.rds`, where they are now empty, so those
three checks no longer give `TRUE`.
