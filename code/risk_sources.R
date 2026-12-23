# =============================================================================
# risk_sources.R - one place to read the risk-isoform sources, WITHOUT Walker et al. 2019 (2026-12-10). Why: Walker 2019 reports gene-
# level FOCUS / TWAS results (its S7 rows name no transcript; the coordinates are the gene span); the transcript IDs on those rows
# were assigned when the database was built, so they are not
# isoform-level evidence (see the Fig 5 notes: INO80E-207 +6.7, C4A-230 Z 13.6 etc. were such assignments). Walker rows occur only for SCZ.
#   read_risk_tab(sheet)  the isoform risk workbook (isoform_level_corroborated_hits_10-4-26.xlsx), e.g. "SCZ_All":
#                         rows whose only study is Walker2019 are dropped (SCZ_All 45, SCZ_Dev 25, SCZ_Adult 24); on rows that also
#                         have other studies, Walker2019 is removed from Studies and N_Studies is recounted (8 SCZ_All rows; their
#                         Best_Method is never a Walker method, so the rest of the row stands)
#   read_risk_db(sheet)   the source database (Splicing_Isoform_Database_16-3-26.xlsx): rows with Paper == "Walker2019" dropped from the
#                         summary sheets (CI isoform 29 adult + 30 dev, CI splicing 218 + 201); the raw Walker2019_* sheets come back empty
# RISK_KEEP_WALKER=1 restores the original files exactly (to reproduce figures made before 2026-12-10).
# Needs ROOT (project root) to be set by the calling script.
# =============================================================================
RISK_WB_FILE <- file.path(ROOT, "data/iso_risk/isoform_level_corroborated_hits_10-4-26.xlsx")
RISK_DB_FILE <- file.path(ROOT, "data/iso_risk/Splicing_Isoform_Database_16-3-26.xlsx")
RISK_KEEP_WALKER <- Sys.getenv("RISK_KEEP_WALKER", "0") == "1"
RISK_EXCLUDED_STUDY <- "Walker2019"

read_risk_tab <- function(sheet) {
  x <- data.table::as.data.table(readxl::read_excel(RISK_WB_FILE, sheet = sheet))
  if (RISK_KEEP_WALKER || !"Studies" %in% names(x) || nrow(x) == 0) return(x)
  stv <- as.character(x$Studies)                                       # an all-empty column is read as logical
  st <- lapply(strsplit(ifelse(is.na(stv), "", stv), ";\\s*"), function(v) v[nzchar(v)])
  kept <- lapply(st, setdiff, RISK_EXCLUDED_STUDY)
  drop <- lengths(st) > 0 & lengths(kept) == 0                       # rows that rest on Walker alone
  x <- x[!drop]; kept <- kept[!drop]
  x[, Studies := vapply(kept, paste, "", collapse = "; ")]
  if ("N_Studies" %in% names(x)) x[, N_Studies := as.numeric(lengths(kept))]
  x[]
}

read_risk_db <- function(sheet, ...) {
  x <- data.table::as.data.table(suppressWarnings(suppressMessages(readxl::read_excel(RISK_DB_FILE, sheet, guess_max = 1e5, ...))))
  if (RISK_KEEP_WALKER) return(x)
  if (startsWith(sheet, RISK_EXCLUDED_STUDY)) return(x[0])
  if ("Paper" %in% names(x)) x <- x[is.na(Paper) | Paper != RISK_EXCLUDED_STUDY]
  x[]
}
cat(sprintf("[risk_sources] Walker 2019 rows %s\n", if (RISK_KEEP_WALKER) "KEPT (RISK_KEEP_WALKER=1)" else "excluded"))
