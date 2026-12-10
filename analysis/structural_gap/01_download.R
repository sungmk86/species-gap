# Step 1 inputs: download the files used to find drug binding pockets in PDB.
#
#   BioLiP annotation   every ligand-protein binding site in the PDB, with the
#                       binding residues and the UniProt ID of the protein chain.
#                       https://zhanggroup.org/BioLiP/ (updated weekly)
#   UniChem src1src3    ChEMBL compound ID -> PDB ligand code (CCD), so a drug
#                       can be found in BioLiP.
#                       https://ftp.ebi.ac.uk/pub/databases/chembl/UniChem/
#
# Files go to data/raw/biolip/YYYYMMDD/ and data/raw/unichem/YYYYMMDD/ (UTC date
# of the run), each with manifest.tsv. A file that is already there is not
# downloaded again. Do not edit files under data/raw.
#
# Run from the repository root:
#   mamba run -n species-gap Rscript analysis/structural_gap/01_download.R

file_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
if (length(file_arg) != 1) stop("Run this file with Rscript.")
here <- dirname(normalizePath(sub("^--file=", "", file_arg)))
source(file.path(here, "helpers.R"))
repo <- find_repo_root(here)

today <- format(Sys.time(), "%Y%m%d", tz = "UTC")

biolip_dir <- file.path(repo, "data", "raw", "biolip", today)
biolip <- rbind(
  # The full (redundant) file keeps every PDB entry. The non-redundant file
  # (BioLiP_nr.txt.gz) keeps one entry per protein and can drop the entry with
  # the drug we look for.
  download_once("https://zhanggroup.org/BioLiP/download/BioLiP.txt.gz", biolip_dir),
  # Column definitions of BioLiP.txt
  download_once("https://zhanggroup.org/BioLiP/download/readme.txt", biolip_dir)
)
write.table(biolip, file.path(biolip_dir, "manifest.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

unichem_dir <- file.path(repo, "data", "raw", "unichem", today)
unichem <- download_once(
  "https://ftp.ebi.ac.uk/pub/databases/chembl/UniChem/data/wholeSourceMapping/src_id1/src1src3.txt.gz",
  unichem_dir
)
write.table(unichem, file.path(unichem_dir, "manifest.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

print(rbind(biolip, unichem)[, c("file", "size_bytes", "sha256")])
