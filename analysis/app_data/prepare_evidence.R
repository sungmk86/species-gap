# 03_shiny_species-gap_v1: build the data for the score evidence pop-ups
#
# Run (in the repository root, after prepare_rank_data.R and download_extra.R):
#   mamba run -n species-gap Rscript analysis/app_data/prepare_evidence.R
# Output: web/data/evidence.rds
#
# For every target in the ranking table (real data)
#   - human and mouse UniProt ids and protein sequences (M1 sequence alignment, M2 3D structure = AlphaFold DB)
#   - human and mouse gene positions (M3 genomic context: neighboring genes and ortholog links)
#   - genes in the same Reactome pathways (candidate nodes of the M4 GRN picture)
# Downloaded source files are never modified.

suppressMessages(library(arrow))

# Data folder: data/ of this repository. To use another folder, set the environment variable SPECIES_GAP_DATA (for example in ~/.Renviron)
species_data <- Sys.getenv("SPECIES_GAP_DATA", unset = "data")
raw <- file.path(species_data, "raw")
ot <- file.path(raw, "opentargets/20261125")
up_dir <- file.path(raw, "uniprot/20261201")
en_dir <- file.path(raw, "ensembl/20261201")

tri <- readRDS("web/data/rank.rds")$triples
targets <- unique(tri$targetId)

# ---- 1. Human gene positions, UniProt, pathways (OT target) ----
tg <- as.data.frame(as_arrow_table(open_dataset(file.path(ot, "target")))[, c(
  "id", "approvedSymbol", "biotype", "genomicLocation", "proteinIds", "pathways")])
hpos <- cbind(tg[, c("id", "approvedSymbol", "biotype")], as.data.frame(tg$genomicLocation))
names(hpos) <- c("id", "symbol", "biotype", "chr", "start", "end", "strand")

h_uniprot <- vapply(tg$proteinIds, function(x) {
  if (is.null(x) || nrow(x) == 0) return(NA_character_)
  sp <- x$id[x$source == "uniprot_swissprot"]
  if (length(sp)) sp[1] else NA_character_
}, "")
names(h_uniprot) <- tg$id

# pathway -> genes (protein-coding genes only)
pw_long <- do.call(rbind, lapply(seq_len(nrow(tg)), function(i) {
  p <- tg$pathways[[i]]
  if (is.null(p) || nrow(p) == 0 || tg$biotype[i] != "protein_coding") return(NULL)
  data.frame(gene = tg$id[i], pathwayId = p$pathwayId, pathway = p$pathway, stringsAsFactors = FALSE)
}))

# ---- 2. Mouse: orthologs (table from step 02), gene positions, UniProt ----
idt <- read.delim(file.path(species_data, "processed", "ensembl_orthologs", "002_human_mouse_identity.tsv"))
orth <- read.delim(file.path(raw, "ensembl/20261130/ensembl_human_mouse_orthologs.tsv"), check.names = FALSE)
orth <- orth[orth[[3]] != "", c(1, 3)]
names(orth) <- c("human", "mouse")

mg <- read.delim(file.path(en_dir, "mouse_genes.tsv"), check.names = FALSE)
mg <- mg[mg[[1]] != "[success]", ]
mpos <- data.frame(id = mg[[1]], symbol = mg[[2]], chr = mg[[3]], start = as.integer(mg[[4]]),
                   end = as.integer(mg[[5]]), strand = as.integer(mg[[6]]), biotype = mg[[7]], stringsAsFactors = FALSE)
mu <- read.delim(file.path(en_dir, "mouse_gene_uniprot.tsv"), check.names = FALSE)
mu <- mu[mu[[2]] != "" & mu[[1]] != "[success]", ]

# ---- 3. Sequences (UniProt Swiss-Prot) ----
read_fasta <- function(f) {
  x <- readLines(gzfile(f))
  h <- grep("^>", x)
  acc <- sub("^>sp\\|([^|]+)\\|.*", "\\1", x[h])
  seqs <- vapply(seq_along(h), function(k) {
    a <- h[k] + 1; b <- if (k < length(h)) h[k + 1] - 1 else length(x)
    paste(x[a:b], collapse = "")
  }, "")
  setNames(seqs, acc)
}
hseq <- read_fasta(file.path(up_dir, "human_reviewed.fasta.gz"))
mseq <- read_fasta(file.path(up_dir, "mouse_reviewed.fasta.gz"))

# ---- 4. One row per target ----
m_of <- idt$mouseGeneId[match(targets, idt$humanGeneId)]
m_of[!(idt$hasMouseOrtholog[match(targets, idt$humanGeneId)] %in% TRUE)] <- NA
m_uniprot <- vapply(m_of, function(g) {
  if (is.na(g)) return(NA_character_)
  a <- mu[[2]][mu[[1]] == g]
  a <- a[a %in% names(mseq)]
  if (length(a)) a[1] else NA_character_
}, "")
hu <- h_uniprot[targets]
hu[!(hu %in% names(hseq))] <- NA

prot <- data.frame(
  targetId = targets,
  symbol = hpos$symbol[match(targets, hpos$id)],
  humanUniprot = unname(hu),
  mouseGene = m_of,
  mouseSymbol = mpos$symbol[match(m_of, mpos$id)],
  mouseUniprot = unname(m_uniprot),
  stringsAsFactors = FALSE
)
prot$humanSeq <- unname(hseq[prot$humanUniprot])
prot$mouseSeq <- unname(mseq[prot$mouseUniprot])

# Pathway genes: keep only the pathways that contain a target of the ranking table (smaller file)
pw_keep <- unique(pw_long$pathwayId[pw_long$gene %in% targets])
pw_long <- pw_long[pw_long$pathwayId %in% pw_keep, ]
pw_long$symbol <- hpos$symbol[match(pw_long$gene, hpos$id)]

ev <- list(
  made = Sys.time(),
  prot = prot,
  hpos = hpos[!is.na(hpos$start), ],
  mpos = mpos,
  orth = orth,
  pathways = pw_long
)
saveRDS(ev, "web/data/evidence.rds")
cat("Targets", length(targets), "\n")
cat("With a human sequence", sum(!is.na(prot$humanSeq)), "/ with a mouse sequence", sum(!is.na(prot$mouseSeq)), "\n")
cat("Targets with a pathway", sum(targets %in% pw_long$gene), "\n")
cat("Saved: web/data/evidence.rds\n")
