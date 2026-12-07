# v6_schooling_level_data.R: outcome construction for Table 5e (schooling level), v6.13 (6 Oct 2026). Rules fixed in the project notes (v6.13 amendment) before any estimate.
# Source variable: EDCAT7_TC1 (highest level of formal education, 7 categories, ISCED 1997; present in all 12 headline country files). Codes 1 primary or less, 2 lower secondary, 3 upper secondary,
# 4 post-secondary non-tertiary, 5 tertiary professional (5B), 6 tertiary bachelor (5A), 7 master/research. Writes PIAAC/cache/v6_edlevel.rds (rowid, EDCAT7) in the row order of step7_respondents.rds
# (checked against PVNUM1, SPFWT0, AGEG5LFS and the country). Never overwrites step7_respondents.rds or v6_respondents.rds. Needs the objects of v6_build.R (P, V6_CACHE).
# sl_build(): rowid -> L (EDCAT7 >= 2, v6.14), U (EDCAT7 >= 3), T (>= 5), B (>= 6), lvl (1 below upper secondary, 2 upper secondary incl. post-secondary non-tertiary, 3 tertiary); NA where EDCAT7 is missing.
SL_RDS <- file.path(V6_CACHE, "v6_edlevel.rds")
if (!file.exists(SL_RDS)) {
  suppressPackageStartupMessages(library(haven)); step7 <- readRDS(file.path(P, "step7_respondents.rds"))
  eur <- c("AUT","BEL","HRV","CZE","DNK","GBR","EST","FIN","FRA","DEU","HUN","IRL","ITA","LVA","LTU","NOR","POL","PRT","SVK","ESP","SWE")
  want <- c("CNTRYID","AGE_R","AGEG5LFS","AGEG10LFS","SPFWT0","GENDER_R","A2_Q03A","PAREDC2","YRSQUALC2","YRSQUALC2_C", paste0("PVLIT",1:10), paste0("PVNUM",1:10), paste0("PVAPS",1:10), "EDCAT7_TC1")   # step7 want + EDCAT7_TC1
  fs <- list.files(file.path(P, "Second"), pattern = "[.](sav|sas7bdat)$", ignore.case = TRUE, full.names = TRUE); fs <- fs[toupper(substr(basename(fs), 4, 6)) %in% eur]
  new <- bind_rows(lapply(fs, function(f) {
    d <- if (grepl("sas7bdat$", f, ignore.case = TRUE)) haven::read_sas(f) else { nm0 <- names(haven::read_sav(f, n_max = 0)); haven::read_sav(f, col_select = all_of(nm0[toupper(nm0) %in% toupper(want)])) }
    names(d) <- toupper(names(d)); d <- d[, intersect(want, names(d))]
    d %>% mutate(across(everything(), ~ as.numeric(haven::zap_labels(.x)))) %>% mutate(iso3c = toupper(substr(basename(f), 4, 6))) }))
  same <- function(a, b) all((is.na(a) & is.na(b)) | (!is.na(a) & !is.na(b) & a == b))
  stopifnot("row count differs from step7_respondents.rds" = nrow(new) == nrow(step7), same(new$PVNUM1, step7$PVNUM1), same(new$SPFWT0, step7$SPFWT0), same(new$AGEG5LFS, step7$AGEG5LFS), same(new$iso3c, step7$iso3c))
  saveRDS(tibble(rowid = seq_len(nrow(new)), EDCAT7 = ifelse(new$EDCAT7_TC1 %in% 1:7, new$EDCAT7_TC1, NA_real_)), SL_RDS)
}
SLX <- readRDS(SL_RDS)
sl_build <- function(X) X %>% transmute(rowid, EDCAT7, L = ifelse(is.na(EDCAT7), NA_real_, as.numeric(EDCAT7 >= 2)), U = ifelse(is.na(EDCAT7), NA_real_, as.numeric(EDCAT7 >= 3)), T = ifelse(is.na(EDCAT7), NA_real_, as.numeric(EDCAT7 >= 5)), B = ifelse(is.na(EDCAT7), NA_real_, as.numeric(EDCAT7 >= 6)),
                                        lvl = case_when(EDCAT7 <= 2 ~ 1, EDCAT7 %in% 3:4 ~ 2, EDCAT7 >= 5 ~ 3, TRUE ~ NA_real_))
