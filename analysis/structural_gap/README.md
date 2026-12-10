# structural_gap

M2 of the MINDGap app: how different the drug binding pocket is between the
human target protein and its mouse ortholog. Scored per drug x target.

Where the pocket comes from (decided 2026-12-08):

1. **PDB** (source a): an experimental structure in which the same drug is
   bound to the human target protein. Binding residues from BioLiP.
2. **Predicted** (source b): for pairs without such a structure, the pocket
   predicted by P2Rank on the AlphaFold model of the human protein (rank-1
   pocket). Residues with AlphaFold confidence pLDDT < 50 are dropped from it
   (decided 2026-12-08; `MIN_PLDDT` changes the cut-off). Below 50 AlphaFold
   usually has no fixed shape, and those residues made most gap positions.
   If half or more of the pocket is dropped, or fewer than 5 residues are left,
   the pair gets no score (`m2` missing, status `low_plddt`).

A `pocket_source` column keeps the two apart.

Score: `m2 = 100 × sum of Grantham distances / (215 × number of positions used)`.
The distance is 0 for a match. For two different standard amino acids, use
[Grantham (1974), Table 2](https://doi.org/10.1126/science.185.4154.862)
([AAindex GRAR740104](https://www.genome.jp/entry/aaindex:GRAR740104)).
A standard amino acid opposite a gap counts as 215. If either residue is
non-standard (for example X or U), exclude the position from both the sum and
the count. If no positions remain, `m2` is missing.

`m2_pct` keeps the original percentage of pocket residues that differ, including
gaps.
Both scores use the same human–mouse sequence alignment as M1, not mouse structures.

Scope: small-molecule drugs. Antibody and protein drugs (epitopes) are not
covered yet.

## Once

From the repository root:

```text
mamba env create -f environment.yml
mamba activate species-gap
```

Steps 0-2 and 6 use the `species-gap` env (`r-base`, `r-openssl`; `align.R`
also needs `Rcpp` and a C++ compiler). `00_pairs.R` also reads `.rds` files of
the MINDGap app (see Inputs).

Pocket prediction needs Java and P2Rank:

```text
mamba env create -f analysis/structural_gap/environment_p2rank.yml
mamba run -n species-gap Rscript analysis/structural_gap/03_install_p2rank.R
```

`environment_p2rank.yml` installs OpenJDK 21.0.13.1 in an env named `p2rank`.
`03_install_p2rank.R` downloads P2Rank 2.5.1 (276 MB,
SHA256 d243f2d9036ac053fefb9407b5fe1c85f4fe077c519fd975ac585e995feab274) to
`~/tools/p2rank_2.5.1/` (set `P2RANK_HOME` for another folder).

## Run

From the repository root:

```text
mamba run -n species-gap Rscript analysis/structural_gap/00_pairs.R
mamba run -n species-gap Rscript analysis/structural_gap/01_download.R
mamba run -n species-gap Rscript analysis/structural_gap/02_pdb_pockets.R
mamba run -n species-gap Rscript analysis/structural_gap/04_download_alphafold.R
mamba run -n species-gap Rscript analysis/structural_gap/05_predicted_pockets.R
mamba run -n species-gap Rscript analysis/structural_gap/06_pocket_score.R
```

| Script | What it does | Time |
|---|---|---|
| `00_pairs.R` | Small-molecule drug-target pairs from the MINDGap app table | seconds |
| `01_download.R` | Downloads BioLiP and the UniChem ChEMBL -> PDB ligand map | a few minutes |
| `02_pdb_pockets.R` | Finds PDB binding sites with the same drug on the human target | under 1 minute |
| `03_install_p2rank.R` | Downloads and unpacks P2Rank | under 1 minute |
| `04_download_alphafold.R` | Downloads the AlphaFold human proteome archive (4.8 GB) and unpacks the target models | long; the EBI server drops connections, run again to continue |
| `05_predicted_pockets.R` | Runs P2Rank on the AlphaFold models and picks one pocket per pair | about 10 minutes |
| `06_pocket_score.R` | M2 score per pair | under 1 minute |
| `helpers.R` | Shared functions (repository root, download, SHA256) | |
| `align.R` | Global alignment (Needleman-Wunsch, BLOSUM62), same as M1 | |

`01_download.R` does not download a file again when it is already there.
The EBI FTP server sometimes refuses connections. Run the script again
later if the UniChem download fails.

## Inputs

| File | Source |
|---|---|
| MINDGap app `data/rank.rds`, `data/evidence.rds` | App ranking table (Open Targets 26.09 drug-target-disease rows) and UniProt IDs per target. Set `MINDGAP_APP_DATA` to the app `data` folder if it is not the default in `00_pairs.R`. |
| `data/raw/biolip/YYYYMMDD/BioLiP.txt.gz` | [BioLiP](https://zhanggroup.org/BioLiP/): every ligand-protein binding site in the PDB. Column definitions in `readme.txt` in the same folder. Updated weekly, so a later download can give slightly different counts. |
| `data/raw/unichem/YYYYMMDD/src1src3.txt.gz` | [UniChem](https://www.ebi.ac.uk/unichem/): ChEMBL compound ID -> PDB ligand code (CCD). |

Each raw folder has `manifest.tsv` (URL, size, SHA256, download time).
`02_pdb_pockets.R` uses the newest dated folder; set `BIOLIP_DATE` or
`UNICHEM_DATE` (for example `20261208`) to use another one.
Do not edit files under `data/raw`.

## Outputs

In `data/processed/structural_gap/`:

| File | One row per | Columns |
|---|---|---|
| `pairs_small_molecule.tsv` | drug x target | drugId, drug, targetId, target, humanUniprot, mouseUniprot |
| `pdb_pockets.tsv` | drug x target x PDB binding site | ccd (PDB ligand code), pdb, chain, resolution, site, ligand_chain, ligand_serial, res_pdb (binding residues, PDB numbering), res_renum (numbered from 1 along receptor_seq), receptor_seq |
| `pocket_source.tsv` | drug x target | ccd, n_pdb_sites, n_pdb_entries, best_resolution, pocket_source (`PDB` or empty) |
| `alphafold_models/`, `alphafold_models.tsv` | human protein | unpacked AlphaFold models; status ok / multi_fragment / not_found |
| `p2rank/` | human protein | raw P2Rank output |
| `predicted_pockets.tsv` | protein x predicted pocket | uniprot, rank, score, probability, n_residues, residues (UniProt positions) |
| `pockets_by_pair.tsv` | drug x target | pocket_source (`PDB` / `predicted` / empty); rank-1 predicted pocket used (`predicted_residues`, pLDDT >= 50), before the filter (`predicted_residues_all`) and number dropped (`predicted_n_low_plddt`) |
| `m2_scores.tsv` | drug x target | n_pocket, n_same, n_similar, n_different, n_gap, m2, changes (e.g. `Y108F`), status |

## Expected result (downloads of 2026-12-08)

| Step | Pairs |
|---|---|
| Small-molecule drug-target pairs (2,554 drugs, 1,098 targets) | 7,761 |
| Drug has a PDB ligand code | 2,805 |
| Drug is bound to any protein in BioLiP | 2,754 |
| Drug is bound to the human target (`pocket_source = PDB`) | 702 |
| Left for the predicted pocket (step 2) | 7,059 |

The 702 pairs come from 2,108 binding sites in 1,251 PDB entries.
BioLiP has 1,142,883 binding sites in total.

File checksums (SHA256) of these downloads:

- `BioLiP.txt.gz` 8d5bb6fbbdb966a791da7b30b601e626df3e400f276430b5b0559b15adc1e4d2
- `src1src3.txt.gz` 0e891aa1509f71b4e69a3d06d8ed618a918881898cf058833e01745f54fc4b1a

AlphaFold models of the 1,096 human targets: 1,086 single models, 6 split
into fragments (longer than 2,700 amino acids, not used), 4 not in the archive.

| Pocket source (`pockets_by_pair.tsv`) | Pairs |
|---|---|
| PDB | 702 |
| predicted (P2Rank rank 1) | 6,905 |
| none (no AlphaFold model or no predicted pocket) | 154 |

| M2 status (`m2_scores.tsv`) | Pairs |
|---|---|
| ok | 6,564 |
| low_plddt (too little of the predicted pocket left after the pLDDT filter) | 5 |
| no_mouse (no mouse ortholog UniProt) | 1,037 |
| no_pocket | 154 |
| pdb_not_mapped (PDB residue numbers could not be mapped to UniProt; TLR4) | 1 |

Rank-1 predicted pockets of 1,000 proteins have 24,994 residues; 624 (2.5%, in
184 proteins) have pLDDT < 50 and are dropped. No pocket becomes empty, but
18 pairs keep too little of the pocket (half or more dropped, or fewer than 5
residues left) and get no score; 13 of them had no mouse ortholog anyway.

| Pocket source | Scored pairs | Pocket residues (median) | M2 = 0 | M2 mean (Grantham) |
|---|---|---|---|---|
| PDB | 625 | 9 | 87% | 0.6 |
| predicted | 5,939 | 23 | 72% | 0.7 |

Pairs with at least one gap position: 52 (84 before the pLDDT filter).

## Notes

- Only the parent drug ID is matched. Salt forms were merged into the parent
  when the app table was built.
- Only structures of the human protein count. The same drug bound to the mouse
  protein adds 28 pairs; they are not used.
- For a PDB pocket only the best-resolution binding site of the pair is used.
- A predicted pocket is the same for every drug of a target.
- Cite P2Rank: Krivak R, Hoksza D. P2Rank: machine learning based tool for
  rapid and accurate prediction of ligand binding sites from protein structure.
  J Cheminform 2018;10:39.
- AlphaFold DB models are CC BY 4.0. Cite: Varadi M et al. Nucleic Acids Res 2024;52:D368-D375.
- Cite BioLiP: Yang J, Roy A, Zhang Y. BioLiP: a semi-manually curated database
  for biologically relevant ligand-protein interactions. Nucleic Acids Res
  2013;41:D1096-D1103.
