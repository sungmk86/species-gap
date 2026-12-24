# Compute M1 with the same Grantham weighting as M2 (requested 2026-12-11)
#   M1 = 100 x (sum of Grantham distances over the human protein positions) / (215 x number of usable human positions)
#   The rules of M2 (analysis/structural_gap/06_pocket_score.R) are applied to the whole protein:
#     identical residue = 0, different residue = Grantham distance (5-215), human residue opposite a gap (missing in mouse) = 215,
#     positions with a residue outside the standard 20 (X, U, etc.) are left out. Residues found only in mouse (gap on the human side) are not counted (based on the human length).
#   Alignment: align.R in this folder (Needleman-Wunsch, BLOSUM62, gap 10 / 0.5), human and mouse UniProt sequences (evidence.rds$prot)
# Run (in the repository root, after prepare_evidence.R):
#   mamba run -n species-gap Rscript analysis/app_data/prepare_m1_grantham.R
# Output: web/data/m1_grantham.rds (one row per target)
# Data folder: data/ of this repository. To use another folder, set the environment variable SPECIES_GAP_DATA (for example in ~/.Renviron)
species_data <- Sys.getenv("SPECIES_GAP_DATA", unset = "data")
# align.R does not align if there are more than 16 million cells (about 4,000 x 4,000 residues; the limit protected the memory of the app,
#   which aligned on screen until 2026-12-24). This script raises the limit to 30 million cells for long proteins such as RYR1, RYR3,
#   PRKDC and APOB. The file align.R itself is unchanged.
eval(parse(text = sub("> 1.6e7", "> 3e7", paste(readLines("analysis/app_data/align.R"), collapse = "\n"), fixed = TRUE)))
prot <- readRDS("web/data/evidence.rds")$prot

# Grantham (1974) distance table: same numbers as 06_pocket_score.R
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
64 96 133 152 192 96 121 109 84 29 32 97 21 50 68 124 69 88 55 0", what = integer(), quiet = TRUE)
grantham[upper.tri(grantham, diag = TRUE)] <- triangle
grantham <- grantham + t(grantham)
stopifnot(isSymmetric(grantham), max(grantham) == 215L, grantham["L", "I"] == 5L, grantham["C", "W"] == 215L, grantham["F", "Y"] == 22L)

clean <- function(s) gsub("[^ARNDCQEGHILKMFPSTWYVBZX]", "X", toupper(s))
one <- function(h, m) {
  al <- tryCatch(align_pair(clean(h), clean(m)), error = function(e) NULL)
  if (is.null(al)) return(c(m1 = NA, n_used = NA, n_excluded = NA, grantham_sum = NA, pct_diff = NA))
  al <- al[al$h != "-", ]                                   # human positions only
  i <- match(al$h, aa20); j <- match(al$m, aa20)
  d <- rep(NA_integer_, nrow(al))
  ok <- !is.na(i) & !is.na(j); d[ok] <- grantham[cbind(i[ok], j[ok])]
  d[!is.na(i) & al$m == "-"] <- 215L
  used <- !is.na(d)
  c(m1 = 100 * sum(d[used]) / (215 * sum(used)), n_used = sum(used), n_excluded = sum(!used),
    grantham_sum = sum(d[used]), pct_diff = 100 * mean(al$h[used] != al$m[used]))
}
# Collect the sequences (decided 2026-12-11)
#   human: UniProt Swiss-Prot (evidence.rds), otherwise the Ensembl 116 canonical protein
#   mouse: UniProt Swiss-Prot (Ensembl gene -> UniProt table), otherwise the Ensembl 116 canonical protein
#     (Swiss-Prot = entries checked by curators. The Ensembl sequence is used for mouse proteins that have not been checked yet)
raw <- file.path(species_data, "raw")
read_fa <- function(f, key) { x <- readLines(if (grepl("gz$", f)) gzfile(f) else f); h <- grep("^>", x)
  s <- vapply(seq_along(h), function(k) paste(x[(h[k] + 1):(if (k < length(h)) h[k + 1] - 1 else length(x))], collapse = ""), "")
  setNames(s, key(x[h])) }
sp_m <- read_fa(file.path(raw, "uniprot/20261201/mouse_reviewed.fasta.gz"), function(h) sub("^>sp\\|([^|]+)\\|.*", "\\1", h))
ens <- c(read_fa(file.path(raw, "ensembl/20261211/canonical_protein_missing.fasta"), function(h) sub("^>(\\S+).*", "\\1", h)),
         read_fa(file.path(raw, "ensembl/20261211/canonical_protein_candidates.fasta"), function(h) sub("^>(\\S+).*", "\\1", h)))
mu <- read.delim(file.path(raw, "ensembl/20261201/mouse_gene_uniprot.tsv")); mu <- mu[mu[[2]] %in% names(sp_m), ]
mouse_seq <- function(g) { a <- mu[[2]][mu[[1]] == g]; if (length(a)) return(c(sp_m[[a[1]]], "UniProt Swiss-Prot"))
  if (!is.na(ens[g])) return(c(ens[[g]], "Ensembl canonical")); c(NA, NA) }
# Mouse counterpart candidates (Ensembl 116 BioMart). If there is a one-to-one counterpart, only that one; otherwise (one-to-many, many-to-many) all candidates are computed and the lowest M1 is used (decided 2026-12-11)
o <- read.delim(file.path(raw, "ensembl/20261130/ensembl_human_mouse_orthologs.tsv"), check.names = FALSE)
names(o)[1:5] <- c("h", "hs", "m", "ms", "type"); o <- o[o$m != "", ]
t0 <- Sys.time()
rows <- lapply(seq_len(nrow(prot)), function(k) {
  g <- prot$targetId[k]; hs <- prot$humanSeq[k]; if (is.na(hs) && !is.na(ens[g])) hs <- ens[[g]]
  oo <- unique(o[o$h == g, c("m", "ms", "type")])
  base <- data.frame(targetId = g, m1 = NA_real_, n_used = NA, n_excluded = NA, grantham_sum = NA, pct_diff = NA,
                     mouseGene = NA_character_, mouseSymbol = NA_character_, orthologyType = NA_character_, mouseSeqSource = NA_character_,
                     nCandidates = nrow(oo), nScored = 0L, humanSeqUsed = hs, mouseSeqUsed = NA_character_, humanSeqSource = ifelse(is.na(prot$humanSeq[k]), ifelse(is.na(hs), NA, "Ensembl canonical"), "UniProt Swiss-Prot"))
  if (!nrow(oo) || is.na(hs)) return(base)
  if (any(oo$type == "ortholog_one2one")) oo <- oo[oo$type == "ortholog_one2one", ][1, ]
  sc <- lapply(seq_len(nrow(oo)), function(j) { ms <- mouse_seq(oo$m[j]); if (is.na(ms[1])) return(NULL); c(one(hs, ms[1]), src = ms[2], j = j, seq = ms[1]) })
  sc <- sc[!vapply(sc, is.null, FALSE)]; sc <- sc[!vapply(sc, function(v) is.na(v[["m1"]]), FALSE)]
  if (!length(sc)) return(base)
  b <- sc[[which.min(vapply(sc, function(v) as.numeric(v[["m1"]]), 0))]]; j <- as.integer(b[["j"]])
  base$m1 <- as.numeric(b[["m1"]]); base$n_used <- as.numeric(b[["n_used"]]); base$n_excluded <- as.numeric(b[["n_excluded"]])
  base$grantham_sum <- as.numeric(b[["grantham_sum"]]); base$pct_diff <- as.numeric(b[["pct_diff"]])
  base$mouseGene <- oo$m[j]; base$mouseSymbol <- oo$ms[j]; base$orthologyType <- oo$type[j]; base$mouseSeqSource <- b[["src"]]; base$mouseSeqUsed <- b[["seq"]]; base$nScored <- length(sc)
  base
})
out <- do.call(rbind, rows)
out$m1 <- round(out$m1, 2); out$pct_diff <- round(out$pct_diff, 2)
saveRDS(out, "web/data/m1_grantham.rds")
cat("Targets", nrow(out), " computed", sum(!is.na(out$m1)), " no mouse counterpart (Ensembl)", sum(out$nCandidates == 0), " time taken", format(Sys.time() - t0), "\n")
print(table(counterpart = out$orthologyType, mouse_sequence = out$mouseSeqSource, useNA = "ifany"))
x <- out[!is.na(out$m1) & out$nCandidates > 0 & out$orthologyType != "ortholog_one2one", ]; cat("Not one-to-one → lowest among the candidates:", nrow(x), "targets\n")
print(summary(out$m1))
cat("Targets with a counterpart that could not be computed:", paste(prot$symbol[match(out$targetId[is.na(out$m1) & out$nCandidates > 0], prot$targetId)], collapse = ", "), "\n")
