# 03_shiny_species-gap_v1: assign ICD-10 and ICD-11 chapters to every disease (requested 2026-12-05: plots per disease group in an "ICD10 tab")
#
# Run (in the repository root, after prepare_rank_data.R; for ICD-11, run download_icd11.R first):
#   mamba run -n species-gap Rscript analysis/app_data/prepare_icd.R
# Output: web/data/icd.rds (diseaseId, icd10, icd10Step, icd11, icd11Step). The app uses it in the "Disease groups (ICD)" tab.
#
# Rules
#   - Source: the dbXRefs column (cross references) of the OT 26.09 disease table
#       ICD-10: codes "ICD10:", "ICD10CM:", "ICD10WHO:". The first 3 characters of the code give the chapter (e.g. K50.9 -> 11 digestive system)
#       ICD-11: the "icd11.foundation:" number is matched with the Foundation URI of the WHO ICD-11 MMS Simple Tabulation -> ChapterNo
#   - If a disease has no code of its own, go up the OT parents (disease.parents) one level at a time and use the chapter of the nearest ancestor that has a code.
#     Step = 0 means its own code, 1 the direct parent, ...
#   - If the codes fall into several chapters, the disease goes into all of them (e.g. Tachycardia -> 09 circulatory system, 18 symptoms), joined with "; ".
suppressMessages(library(arrow))
# Data folder: data/ of this repository. To use another folder, set the environment variable SPECIES_GAP_DATA (for example in ~/.Renviron)
species_data <- Sys.getenv("SPECIES_GAP_DATA", unset = "data")
ot <- file.path(species_data, "raw", "opentargets", "20261125")
icd11_zip <- file.path(species_data, "raw", "who_icd11", "20261205", "SimpleTabulation-ICD-11-MMS-en.zip")
ds <- as.data.frame(as_arrow_table(open_dataset(file.path(ot, "disease")))[, c("id", "name", "dbXRefs", "parents")])
ids <- unique(readRDS("web/data/rank.rds")$triples$diseaseId)

# ICD-10 chapter names: official English chapter titles of WHO ICD-10 (2019) (decided 2026-12-06: English, as for ICD-11)
ch10_name <- c("01 Certain infectious and parasitic diseases (A00-B99)", "02 Neoplasms (C00-D48)",
               "03 Diseases of the blood and blood-forming organs and certain disorders involving the immune mechanism (D50-D89)",
               "04 Endocrine, nutritional and metabolic diseases (E00-E90)", "05 Mental and behavioural disorders (F00-F99)",
               "06 Diseases of the nervous system (G00-G99)", "07 Diseases of the eye and adnexa (H00-H59)",
               "08 Diseases of the ear and mastoid process (H60-H95)", "09 Diseases of the circulatory system (I00-I99)",
               "10 Diseases of the respiratory system (J00-J99)", "11 Diseases of the digestive system (K00-K93)",
               "12 Diseases of the skin and subcutaneous tissue (L00-L99)",
               "13 Diseases of the musculoskeletal system and connective tissue (M00-M99)",
               "14 Diseases of the genitourinary system (N00-N99)", "15 Pregnancy, childbirth and the puerperium (O00-O99)",
               "16 Certain conditions originating in the perinatal period (P00-P96)",
               "17 Congenital malformations, deformations and chromosomal abnormalities (Q00-Q99)",
               "18 Symptoms, signs and abnormal clinical and laboratory findings, not elsewhere classified (R00-R99)",
               "19 Injury, poisoning and certain other consequences of external causes (S00-T98)",
               "20 External causes of morbidity and mortality (V01-Y98)",
               "21 Factors influencing health status and contact with health services (Z00-Z99)",
               "22 Codes for special purposes (U00-U99)")
ch10 <- function(code) {
  c3 <- toupper(substr(sub("^[^:]+:", "", code), 1, 3)); L <- substr(c3, 1, 1); n <- suppressWarnings(as.integer(substr(c3, 2, 3)))
  out <- rep(NA_integer_, length(c3)); ok <- !is.na(n)
  f <- function(l, lo, hi, ch) { i <- ok & L == l & n >= lo & n <= hi; out[i] <<- ch }
  f("A",0,99,1); f("B",0,99,1); f("C",0,99,2); f("D",0,49,2); f("D",50,89,3); f("E",0,90,4); f("F",0,99,5); f("G",0,99,6)
  f("H",0,59,7); f("H",60,95,8); f("I",0,99,9); f("J",0,99,10); f("K",0,95,11); f("L",0,99,12); f("M",0,99,13); f("N",0,99,14)
  f("O",0,99,15); f("P",0,96,16); f("Q",0,99,17); f("R",0,99,18); f("S",0,99,19); f("T",0,98,19)
  for (l in c("V","W","X","Y")) f(l,0,99,20); f("Z",0,99,21); f("U",0,99,22)
  ch10_name[out]
}
par <- setNames(ds$parents, ds$id)
# own code -> otherwise the nearest ancestor
assign_ch <- function(direct) {
  near <- function(id) { cur <- id; seen <- id
    for (step in 1:20) { cur <- setdiff(unique(unlist(par[cur])), seen); if (!length(cur)) break; seen <- c(seen, cur)
      ch <- sort(unique(unlist(direct[cur]))); if (length(ch)) return(c(paste(ch, collapse = "; "), as.character(step))) }
    c(NA_character_, NA_character_) }
  r <- t(vapply(ids, function(id) if (length(direct[[id]])) c(paste(direct[[id]], collapse = "; "), "0") else near(id), c("", "")))
  data.frame(ch = r[, 1], step = as.integer(r[, 2]))
}
d10 <- setNames(lapply(ds$dbXRefs, function(x) sort(unique(na.omit(ch10(x[grepl("^(ICD10|ICD10CM|ICD10WHO):", x)]))))), ds$id)
a10 <- assign_ch(d10)
out <- data.frame(diseaseId = ids, icd10 = a10$ch, icd10Step = a10$step, icd11 = NA_character_, icd11Step = NA_integer_)

if (file.exists(icd11_zip)) {
  td <- tempfile(); unzip(icd11_zip, exdir = td)
  tf <- list.files(td, pattern = "^SimpleTabulation.*\\.txt$", full.names = TRUE, recursive = TRUE)[1]
  st <- read.delim(tf, quote = "\"", stringsAsFactors = FALSE, check.names = FALSE, fileEncoding = "UTF-8-BOM", colClasses = "character")
  fnum <- sub(".*/entity/", "", st[["Foundation URI"]])
  chn <- suppressWarnings(as.integer(st$ChapterNo))
  # chapter names: titles of the rows with ClassKind = chapter
  chap <- st[st$ClassKind == "chapter", ]
  # chapter numbers: 01-26 with two digits; V (functioning) and X (extension codes) unchanged
  chap_no <- ifelse(grepl("^[0-9]+$", chap$ChapterNo), sprintf("%02d", suppressWarnings(as.integer(chap$ChapterNo))), chap$ChapterNo)
  chap_lab <- setNames(paste0(chap_no, " ", gsub("^[- ]+", "", chap$Title)), chap$ChapterNo)
  f2c <- setNames(chap_lab[st$ChapterNo], fnum)
  d11 <- setNames(lapply(ds$dbXRefs, function(x) { n <- sub("^icd11.foundation:", "", x[startsWith(x, "icd11.foundation:")])
    sort(unique(na.omit(unname(f2c[n])))) }), ds$id)
  a11 <- assign_ch(d11)
  out$icd11 <- a11$ch; out$icd11Step <- a11$step
} else message("No ICD-11 file (run download_icd11.R first). ICD-11 chapters are left empty.")

saveRDS(out, "web/data/icd.rds")
cat("Diseases", nrow(out), "\n")
for (v in c("icd10", "icd11")) { s <- out[[paste0(v, "Step")]]
  cat(v, ": own code", sum(s == 0, na.rm = TRUE), "/ from an ancestor", sum(s > 0, na.rm = TRUE), "/ none", sum(is.na(out[[v]])),
      "/ 2 or more chapters", sum(grepl(";", out[[v]])), "\n") }
cat("Saved: web/data/icd.rds\n")
