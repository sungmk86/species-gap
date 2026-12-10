# Step 2 setup: download P2Rank (pocket prediction program) and unpack it.
#
# P2Rank: https://github.com/rdk/p2rank (Krivak R, Hoksza D. J Cheminform 2018;10:39)
# It is a program, not data, so it goes outside the repository:
#   P2RANK_HOME (default ~/tools) / p2rank_2.5.1 / prank
# Java comes from the p2rank conda env (environment_p2rank.yml).
#
# Run from the repository root:
#   mamba env create -f analysis/structural_gap/environment_p2rank.yml   (once)
#   mamba run -n species-gap Rscript analysis/structural_gap/03_install_p2rank.R

file_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
if (length(file_arg) != 1) stop("Run this file with Rscript.")
here <- dirname(normalizePath(sub("^--file=", "", file_arg)))
source(file.path(here, "helpers.R"))

p2rank_version <- "2.5.1"
tools_dir <- path.expand(Sys.getenv("P2RANK_HOME", unset = "~/tools"))
url <- sprintf("https://github.com/rdk/p2rank/releases/download/%s/p2rank_%s.tar.gz",
               p2rank_version, p2rank_version)

row <- download_once(url, tools_dir)
prank <- file.path(tools_dir, paste0("p2rank_", p2rank_version), "prank")
if (!file.exists(prank)) {
  message("Unpacking into ", tools_dir)
  untar(file.path(tools_dir, row$file), exdir = tools_dir)
}
if (!file.exists(prank)) stop("prank not found at ", prank)
cat("P2Rank", p2rank_version, "at", prank, "\n")
cat("Archive", row$file, row$size_bytes, "bytes, SHA256", row$sha256, "\n")
