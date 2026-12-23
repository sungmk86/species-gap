# Rule for merging drug ids of salt forms into the parent drug id (decided 2026-12-02)
#
# Used by: 00_clinical_data/00_build_analysis_set.R, 00_clinical_data/app_report_sets/app.R,
#          02_simple_pilot/001, 005, 03_shiny_species-gap_v1/prepare_rank_data.R  (all of them source this file)
#
# parentId in OT drug_molecule (the parent-child relation of ChEMBL) mixes three kinds.
#   1. Salts, hydrates, solvates: the same drug with a counterion, water, etc. The molecule that binds the target is the same -> merged.
#   2. Isotope labels: deuterated drugs (deucravacitinib etc.), radiotherapeutics (Lu-177 oxodotreotide etc.), imaging agents.
#      These are different drugs with their own approval -> not merged ("different drugs must not be merged", project decision).
#   3. Others (e.g. BORTEZOMIB D-MANNITOL, NOMEGESTROL <- NOMEGESTROL ACETATE) -> not merged.
#
# An id counts as a salt if either of these holds
#   a. The structure (canonicalSmiles) has two or more parts separated by a dot (.) and no isotope mark ([2H], [131I], etc.).
#   b. There is no structure (peptides, oligonucleotides, etc.) and the name is "parent name + salt word" (e.g. TESAMORELIN ACETATE).
# If the parent id is not in the drug_molecule table, the id is not merged (there would be no name for it).

salt_words <- c("ACETATE", "HYDROCHLORIDE", "SODIUM", "DISODIUM", "TRISODIUM", "POTASSIUM", "CALCIUM",
                "SULFATE", "CITRATE", "TARTRATE", "MESYLATE", "PHOSPHATE", "CHLORIDE", "BROMIDE", "MALEATE",
                "FUMARATE", "SUCCINATE", "TOSYLATE", "BESYLATE", "TROMETHAMINE", "MEGLUMINE", "HYDRATE",
                "MONOHYDRATE", "DIHYDRATE", "PAMOATE", "POLISTIREX", "POLACRILEX")

# raw_dir: Open Targets folder (.../opentargets/20261125). Returns a function that takes drug ids and returns the merged ids
make_to_parent <- function(raw_dir) {
  dm <- as.data.frame(arrow::read_parquet(file.path(raw_dir, "drug_molecule", "00000000.parquet"),
                                          col_select = c("id", "name", "parentId", "canonicalSmiles")))
  ch <- dm[!is.na(dm$parentId) & dm$parentId %in% dm$id, ]
  pname <- toupper(dm$name[match(ch$parentId, dm$id)])
  smi <- ch$canonicalSmiles
  multi <- !is.na(smi) & grepl(".", smi, fixed = TRUE)
  iso <- !is.na(smi) & grepl("\\[[0-9]+[A-Z][a-z]?", smi)
  rest <- mapply(function(n, p) {
    if (is.na(n) || is.na(p) || !grepl(p, n, fixed = TRUE)) return(NA_character_)
    trimws(gsub("\\s+", " ", sub(p, "", n, fixed = TRUE)))
  }, toupper(ch$name), pname, USE.NAMES = FALSE)
  name_salt <- vapply(rest, function(r) !is.na(r) && r != "" && all(strsplit(r, " ")[[1]] %in% salt_words), FALSE)
  is_salt <- (multi & !iso) | (is.na(smi) & name_salt)
  map <- setNames(ch$parentId[is_salt], ch$id[is_salt])
  message("   Drug ids treated as salts and merged into the parent: ", sum(is_salt), " / drug ids that have a parent ", nrow(ch))
  function(x) {
    p <- unname(map[as.character(x)])
    ifelse(is.na(p), x, p)
  }
}
