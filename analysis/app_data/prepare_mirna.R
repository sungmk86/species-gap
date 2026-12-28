# 03_shiny_species-gap_v1: M1 for miRNA targets (human-mouse comparison of mature miRNA sequences) (decided 2026-12-02)
#
# Run (in the repository root, after download_mirbase.R and before prepare_rank_data.R):
#   mamba run -n species-gap Rscript analysis/app_data/prepare_mirna.R
# Output: web/data/mirna.rds  (prepare_rank_data.R reads it and replaces M1 of the miRNA targets)
#
# Why: the miRNA identity in Ensembl is based on the precursor (hairpin). The part that does the work is the mature miRNA (about 22 nt),
#     and the drugs (miravirsen, cobomarsen, lademirsen) also bind the mature miRNA. So targets that are not proteins are compared by the sequence of their functional product.
# Rules
#   - human gene MIR21 -> miRBase hsa-miR-21-5p; mouse counterpart gene (Ensembl, e.g. Mir21a) -> mmu-miR-21a-5p
#   - the 5p arm is used (all drugs against the current targets miR-21, miR-122 and miR-155 bind the mature 5p miRNA). 3p if there is no 5p.
#   - identity: align the two mature sequences at the 5' end and compare letter by letter over the length of the shorter one (identical letters / shorter length x 100).
#     Length differences at the 3' end (differences in miRBase annotation) are not counted.
#   - seed region = bases 2-8 from the 5' end (7 nt). Marked as the same in human and mouse or not.

suppressMessages(library(arrow))
# Data folder: data/ of this repository. To use another folder, set the environment variable SPECIES_GAP_DATA (for example in ~/.Renviron)
species_data <- Sys.getenv("SPECIES_GAP_DATA", unset = "data")
ot <- file.path(species_data, "raw", "opentargets", "20261125")
mature_f <- file.path(species_data, "raw", "mirbase", "20261202", "mature.fa")

read_ot <- function(name, cols) as.data.frame(as_arrow_table(open_dataset(file.path(ot, name)))[, cols])
ct <- read_ot("clinical_target", c("drugId", "targetId"))
tg <- read_ot("target", c("id", "approvedSymbol", "biotype"))
mir <- tg[tg$biotype == "miRNA" & tg$id %in% ct$targetId, ]
idt <- read.delim(file.path(species_data, "processed", "ensembl_orthologs", "002_human_mouse_identity.tsv"))
mir$mouseSymbol <- idt$mouseSymbol[match(mir$id, idt$humanGeneId)]

# miRBase mature sequences
x <- readLines(mature_f)
h <- grep("^>", x)
fa <- setNames(x[h + 1], sub("^>(\\S+).*", "\\1", x[h]))

pick <- function(prefix, base) {
  for (arm in c("-5p", "-3p", "")) { nm <- paste0(prefix, base, arm); if (nm %in% names(fa)) return(nm) }
  NA_character_
}
out <- do.call(rbind, lapply(seq_len(nrow(mir)), function(i) {
  hb <- sub("^MIR", "", mir$approvedSymbol[i])                       # MIR21 -> 21
  mb <- if (is.na(mir$mouseSymbol[i])) NA else tolower(sub("^Mir", "", mir$mouseSymbol[i]))   # Mir21a -> 21a
  hn <- pick("hsa-miR-", hb)
  mn <- if (is.na(mb)) NA_character_ else pick("mmu-miR-", mb)
  arm <- function(nm) sub(".*(-[35]p)$|.*", "\\1", nm)                 # "-5p", "-3p" or ""
  if (!is.na(hn) && !is.na(mn) && arm(hn) != arm(mn)) mn <- NA         # do not compare if human and mouse have different arms
  hs <- if (is.na(hn)) NA_character_ else fa[[hn]]
  ms <- if (is.na(mn)) NA_character_ else fa[[mn]]
  ident <- seed_same <- NA
  if (!is.na(hs) && !is.na(ms)) {
    L <- min(nchar(hs), nchar(ms))
    a <- strsplit(substr(hs, 1, L), "")[[1]]; b <- strsplit(substr(ms, 1, L), "")[[1]]
    ident <- round(100 * mean(a == b), 2)
    seed_same <- substr(hs, 2, 8) == substr(ms, 2, 8)
  }
  data.frame(targetId = mir$id[i], symbol = mir$approvedSymbol[i], mouseSymbol = mir$mouseSymbol[i],
             humanMature = hn, humanSeq = hs, mouseMature = mn, mouseSeq = ms,
             identity = ident, seedHuman = substr(hs, 2, 8), seedMouse = substr(ms, 2, 8), seedSame = seed_same,
             ensemblIdentity = idt$identity[match(mir$id[i], idt$humanGeneId)], stringsAsFactors = FALSE)
}))
dir.create("web/data", showWarnings = FALSE)
saveRDS(out, "web/data/mirna.rds")
print(out[, c("symbol", "humanMature", "mouseMature", "identity", "seedHuman", "seedMouse", "seedSame", "ensemblIdentity")], row.names = FALSE)
cat("Saved: web/data/mirna.rds\n")
