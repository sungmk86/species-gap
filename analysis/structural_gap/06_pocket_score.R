# Step 3: M2 score = how different the binding pocket is between human and mouse.
#
#   M2 = 100 x sum(Grantham distances) / (215 x usable pocket residues).
#   A gap opposite a standard residue contributes 215. A position containing a
#   non-standard residue is excluded. m2_pct retains the original percent changed.
#
# Pocket residues, in human UniProt positions:
#   pocket_source = "PDB"        BioLiP binding residues of the best-resolution
#                                PDB site (first row per pair in pdb_pockets.tsv),
#                                moved from the PDB chain sequence to the UniProt
#                                sequence by global alignment
#   pocket_source = "predicted"  P2Rank rank-1 pocket on the AlphaFold model
#                                (AlphaFold residue numbers are UniProt positions)
# Mouse residues: global alignment of the human and mouse UniProt sequences
# (align.R, the same method as M1: Needleman-Wunsch, BLOSUM62, gap 10 / 0.5).
#
# Inputs
#   data/processed/structural_gap/pockets_by_pair.tsv  (05_predicted_pockets.R)
#   data/processed/structural_gap/pdb_pockets.tsv      (02_pdb_pockets.R)
#   data/raw/uniprot/YYYYMMDD/{human,mouse}_reviewed.fasta.gz (newest folder,
#     or UNIPROT_DATE)
#
# Output: data/processed/structural_gap/m2_scores.tsv, one row per drug x target
#   n_pocket, n_same, n_similar, n_different, n_gap (legacy counts);
#   m2, m2_pct, n_used, n_excluded, grantham_sum; changes (e.g. Y108F),
#   change_distances in the same order ("excluded" if outside the alphabet).
#   status: ok / no_pocket / low_plddt (too little of the predicted pocket left after the pLDDT filter, 05) / no_mouse / no_sequence / too_long /
#   pdb_not_mapped / no_standard_residues.
#
# Run from the repository root:
#   mamba run -n species-gap Rscript analysis/structural_gap/06_pocket_score.R

file_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
if (length(file_arg) != 1) stop("Run this file with Rscript.")
here <- dirname(normalizePath(sub("^--file=", "", file_arg)))
source(file.path(here, "helpers.R"))
source(file.path(here, "align.R"))
repo <- find_repo_root(here)
out_dir <- file.path(repo, "data", "processed", "structural_gap")

read_fasta <- function(path) {
  x <- readLines(gzfile(path))
  h <- grepl("^>", x)
  acc <- sub("^>[a-z]+\\|([^|]+)\\|.*", "\\1", x[h])
  seqs <- vapply(split(x[!h], cumsum(h)[!h]), paste, "", collapse = "")
  setNames(seqs, acc)
}
# Letters outside BLOSUM62 (e.g. U, selenocysteine) are scored as X.
clean <- function(s) gsub("[^ARNDCQEGHILKMFPSTWYVBZX]", "X", toupper(s))

# Grantham (1974), Science 185:862-864, Table 2, doi:10.1126/science.185.4154.862.
# Original integer distances, lower triangle by row (AAindex GRAR740104 order).
aa20 <- strsplit("ARNDCQEGHILKMFPSTWYV", "", fixed = TRUE)[[1]]
grantham <- matrix(0L, 20L, 20L, dimnames = list(aa20, aa20))
triangle <- scan(text = "
0
112 0
111 86 0
126 96 23 0
195 180 139 154 0
91 43 46 61 154 0
107 54 42 45 170 29 0
60 125 80 94 159 87 98 0
86 29 68 81 174 24 40 98 0
94 97 149 168 198 109 134 135 94 0
96 102 153 172 198 113 138 138 99 5 0
106 26 94 101 202 53 56 127 32 102 107 0
84 91 142 160 196 101 126 127 87 10 15 95 0
113 97 158 177 205 116 140 153 100 21 22 102 28 0
27 103 91 108 169 76 93 42 77 95 98 103 87 114 0
99 110 46 65 112 68 80 56 89 142 145 121 135 155 74 0
58 71 65 85 149 42 65 59 47 89 92 78 81 103 38 58 0
148 101 174 181 215 130 152 184 115 61 61 110 67 40 147 177 128 0
112 77 143 160 194 99 122 147 83 33 36 85 36 22 110 144 92 37 0
64 96 133 152 192 96 121 109 84 29 32 97 21 50 68 124 69 88 55 0",
                 what = integer(), quiet = TRUE)
stopifnot(length(triangle) == 210L)
grantham[upper.tri(grantham, diag = TRUE)] <- triangle
grantham <- grantham + t(grantham)
stopifnot(isSymmetric(grantham), all(diag(grantham) == 0L),
          min(grantham[upper.tri(grantham)]) == 5L, grantham["L", "I"] == 5L,
          max(grantham) == 215L, grantham["C", "W"] == 215L,
          grantham["A", "V"] == 64L, grantham["V", "E"] == 121L,
          grantham["S", "R"] == 110L, grantham["F", "Y"] == 22L)
grantham_distances <- function(h, m) {
  i <- match(h, aa20); j <- match(m, aa20)
  d <- rep(NA_integer_, length(h))
  standard <- !is.na(i) & !is.na(j)
  d[standard] <- grantham[cbind(i[standard], j[standard])]
  d[(!is.na(i) & m %in% "-") | (h %in% "-" & !is.na(j))] <- 215L
  d
}

uni_dir <- raw_folder(repo, "uniprot", "UNIPROT_DATE")
seq_h <- read_fasta(file.path(uni_dir, "human_reviewed.fasta.gz"))
seq_m <- read_fasta(file.path(uni_dir, "mouse_reviewed.fasta.gz"))

pairs <- read.delim(file.path(out_dir, "pockets_by_pair.tsv"), colClasses = "character", na.strings = "")
pm <- read.delim(file.path(out_dir, "pairs_small_molecule.tsv"), colClasses = "character", na.strings = "")
pairs$mouseUniprot <- pm$mouseUniprot[match(paste(pairs$drugId, pairs$targetId), paste(pm$drugId, pm$targetId))]
pdb <- read.delim(file.path(out_dir, "pdb_pockets.tsv"), colClasses = "character", na.strings = "")
pdb <- pdb[!duplicated(paste(pdb$drugId, pdb$targetId)), ]   # best resolution first (02_pdb_pockets.R)

# Human -> mouse residue per human position, one alignment per protein pair.
hm_cache <- new.env()
human_to_mouse <- function(h, m) {
  key <- paste(h, m)
  if (!is.null(hm_cache[[key]])) return(hm_cache[[key]])
  al <- align_pair(clean(seq_h[[h]]), clean(seq_m[[m]]))
  res <- if (is.null(al)) NULL else {
    al <- al[!is.na(al$hpos), ]
    al[order(al$hpos), c("hpos", "h", "m", "type")]
  }
  assign(key, if (is.null(res)) FALSE else res, envir = hm_cache)
  if (is.null(res)) FALSE else res
}

# PDB chain positions (numbered from 1 along receptor_seq) -> UniProt positions.
# A PDB residue is moved to a UniProt position only where the mapping is
# trustworthy (decided 2026-12-09): at least 80% of the 11 aligned residue pairs
# around it (+-5) are identical. The residue itself may differ (point mutations
# made for crystallisation keep their position). This drops
# residues of fused or engineered parts of a PDB chain (e.g. the TLR4 chain of
# 2Z65 carries a fused VLR fragment), which the global alignment otherwise pins to
# an unrelated end of the protein.
# The window counts only columns where both sequences have a residue, so
# residues missing from the crystal structure (gaps) do not lower the identity.
trusted <- function(al, same = "same", half = 5L, min_identity = 0.8) {
  pair <- which(!is.na(al$hpos) & !is.na(al$mpos))
  s <- al$type[pair] == same
  n <- length(s); i <- seq_len(n); cs <- c(0, cumsum(s))
  lo <- pmax(1L, i - half); hi <- pmin(n, i + half)
  out <- logical(nrow(al))
  out[pair] <- (cs[hi + 1] - cs[lo]) / (hi - lo + 1) >= min_identity
  out
}

pdb_to_uniprot <- function(receptor_seq, h, renum) {
  al <- align_pair(clean(receptor_seq), clean(seq_h[[h]]))
  if (is.null(al)) return(integer(0))
  al <- al[trusted(al) & !is.na(al$hpos) & !is.na(al$mpos), ]   # here hpos = PDB chain, mpos = UniProt
  pos <- as.integer(sub("^[A-Za-z]+", "", strsplit(renum, " +")[[1]]))
  sort(unique(na.omit(al$mpos[match(pos, al$hpos)])))
}

score_one <- function(i) {
  p <- pairs[i, ]
  out <- list(n_pocket = NA, n_same = NA, n_similar = NA, n_different = NA, n_gap = NA,
              m2 = NA_real_, m2_pct = NA_real_, n_used = NA_integer_, n_excluded = NA_integer_,
              grantham_sum = NA_integer_, changes = NA_character_, change_distances = NA_character_,
              status = "ok")
  h <- p$humanUniprot; m <- p$mouseUniprot
  if (is.na(p$pocket_source)) { out$status <- "no_pocket"; return(out) }
  if (is.na(m)) { out$status <- "no_mouse"; return(out) }
  if (!h %in% names(seq_h) || !m %in% names(seq_m)) { out$status <- "no_sequence"; return(out) }
  if (p$pocket_source == "PDB") {
    r <- pdb[pdb$drugId == p$drugId & pdb$targetId == p$targetId, ]
    pos <- pdb_to_uniprot(r$receptor_seq, h, r$res_renum)
    if (length(pos) == 0) { out$status <- "pdb_not_mapped"; return(out) }
  } else {
    # 05 empties the pocket when half or more of it, or all but < 5 residues,
    # had AlphaFold pLDDT < 50 (decided 2026-12-08)
    if (is.na(p$predicted_residues)) { out$status <- "low_plddt"; return(out) }
    pos <- sort(as.integer(strsplit(p$predicted_residues, " +")[[1]]))
  }
  pos <- pos[pos >= 1 & pos <= nchar(seq_h[[h]])]
  map <- human_to_mouse(h, m)
  if (isFALSE(map)) { out$status <- "too_long"; return(out) }
  x <- map[match(pos, map$hpos), ]
  out$n_pocket <- nrow(x)
  out$n_same <- sum(x$type == "same")
  out$n_similar <- sum(x$type == "similar")
  out$n_different <- sum(x$type == "different")
  out$n_gap <- sum(x$type == "gap")
  out$m2_pct <- round(100 * (out$n_pocket - out$n_same) / out$n_pocket, 2)
  d <- grantham_distances(x$h, x$m)
  out$n_used <- sum(!is.na(d))
  out$n_excluded <- sum(is.na(d))
  out$grantham_sum <- sum(d, na.rm = TRUE)
  if (out$n_used > 0L) out$m2 <- 100 * out$grantham_sum / (215 * out$n_used)
  else out$status <- "no_standard_residues"
  changed <- x$type != "same"
  ch <- x[changed, ]
  out$changes <- if (nrow(ch) == 0) "" else paste0(ch$h, ch$hpos, ch$m, collapse = " ")
  cd <- d[changed]
  out$change_distances <- paste(ifelse(is.na(cd), "excluded", as.character(cd)), collapse = " ")
  out
}

message("Scoring ", nrow(pairs), " pairs")
sc <- do.call(rbind, lapply(seq_len(nrow(pairs)), function(i) as.data.frame(score_one(i))))
res <- cbind(pairs[, c("drugId", "drug", "targetId", "target", "humanUniprot", "mouseUniprot",
                       "pocket_source")], sc)
write.table(res, file.path(out_dir, "m2_scores.tsv"), sep = "\t", quote = FALSE,
            row.names = FALSE, na = "")

cat("Drug-target pairs:", nrow(res), "\n")
print(table(status = res$status))
cat("Excluded non-standard pocket positions (summed across pairs):", sum(res$n_excluded, na.rm = TRUE),
    "in", sum(res$n_excluded > 0L, na.rm = TRUE), "pairs\n")
ok <- res[res$status == "ok", ]
for (s in c("PDB", "predicted")) {
  v <- ok$m2[ok$pocket_source == s]
  cat(sprintf("%-9s n = %d, pocket residues median %d, M2 median %.1f, mean %.1f, M2 = 0: %.0f%%\n",
              s, length(v), as.integer(median(ok$n_pocket[ok$pocket_source == s])),
              median(v), mean(v), 100 * mean(v == 0)))
}
