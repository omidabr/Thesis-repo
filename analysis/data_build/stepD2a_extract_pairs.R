# stepD2a: extract the "age when X" / "year when X" variable pairs, the age variables and a few outcomes from every PIAAC public-use file (Cycle 2: 30 files, Cycle 1: all files).
# Cached to PIAAC/data/stepD2_pairs_c2.rds and stepD2_pairs_c1.rds (one row per respondent). No analysis here; stepD2b does the recovery and validation.
suppressPackageStartupMessages({library(haven); library(dplyr)})
P <- file.path(Sys.getenv("PIAAC_DIR", "C:/uni/PADOVA/Thesis/PIAAC"), "data")
# Cycle 2 names (selected variables) and the Cycle 1 equivalents (checked on prgespp1.sav labels: same questions, "_Q" numbering without the 2).
PAIRS <- list(
  c2 = rbind(c("educ_finish", "B2_Q04b1", "B2_Q04b2"), c("educ_dropout", "B2_Q06c1", "B2_Q06c2"), c("job_employer", "D2_Q05a1", "D2_Q05a2"), c("job_business", "D2_Q05b1", "D2_Q05b2"),
             c("last_employer", "E2_Q05a1", "E2_Q05a2"), c("last_business", "E2_Q05b1", "E2_Q05b2"), c("job_stop", "C2_Q09c1", "C2_Q09c2"), c("immigrated", "A2_Q03c1", "A2_Q03c2")),
  c1 = rbind(c("educ_finish", "B_Q01c1", "B_Q01c2"), c("educ_dropout", "B_Q03c1", "B_Q03c2"), c("job_employer", "D_Q05a1", "D_Q05a2"), c("job_business", "D_Q05b1", "D_Q05b2"),
             c("last_employer", "E_Q05a1", "E_Q05a2"), c("last_business", "E_Q05b1", "E_Q05b2"), c("job_stop", "C_Q08c1", "C_Q08c2"), c("immigrated", "J_Q04c1", "J_Q04c2")))
rd <- function(f, ...) if (grepl("sas7bdat$", f, ignore.case = TRUE)) read_sas(f, ...) else read_sav(f, ...)
for (cy in c(2, 1)) {
  out <- file.path(P, sprintf("stepD2_pairs_c%d.rds", cy)); if (file.exists(out)) next
  pr <- PAIRS[[paste0("c", cy)]]
  fs <- list.files(file.path(P, if (cy == 2) "Second" else "First"), pattern = "[.](sav|sas7bdat)$", ignore.case = TRUE, full.names = TRUE)
  want_fixed <- c("CNTRYID", "AGE_R", "AGEG5LFS", "AGEG10LFS", "SPFWT0", "GENDER_R", "PVNUM1", "PVLIT1", "YRSQUALC2", "YRSQUAL", "EDCAT6", "EDCAT7", "LEAVEDU", "A2_Q03A", "J_Q04A", "CNTRYID_E")
  want <- toupper(c(want_fixed, as.vector(pr[, 2:3])))
  res <- bind_rows(lapply(fs, function(f) {
    t0 <- Sys.time(); nm0 <- names(rd(f, n_max = 0)); d <- rd(f, col_select = all_of(nm0[toupper(nm0) %in% want])); names(d) <- toupper(names(d))
    d <- d %>% mutate(across(everything(), ~ as.numeric(zap_labels(.x)))); d$file <- toupper(substr(basename(f), 4, 6)); d$cycle <- cy
    message(basename(f), ": ", nrow(d), " rows, ", ncol(d), " cols, ", round(as.numeric(difftime(Sys.time(), t0, units = "secs"))), "s"); d }))
  saveRDS(res, out)
}
