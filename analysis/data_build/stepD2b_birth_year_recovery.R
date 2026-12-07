# stepD2b: recover birth year where AGE_R is suppressed (lead A). birth_year = year of an event - age at that event, for each year/age pair; median over the available pairs.
# (1) build birth_year_rec with number of sources and spread; (2) validate on every exact-age file of both cycles; (3) selection check for France; (4) France at 5-year bands (constrained by AGEG10LFS) and annual;
# (5) scan of every file, both cycles, European and not. Outputs in PIAAC/data/: stepD2_validation.csv, stepD2_scan.csv, stepD2_selection_FRA.csv, stepD2_rec_resp.rds (all respondents with rec year, sources, spread, rec bands).
suppressPackageStartupMessages({library(dplyr); library(tidyr)})
P <- file.path(Sys.getenv("PIAAC_DIR", "C:/uni/PADOVA/Thesis/PIAAC"), "data")
source(file.path(Sys.getenv("THESIS_REPO", "C:/uni/PADOVA/Thesis/thesis-repo"), "analysis/data_build/stepD2a_extract_pairs.R"))   # defines PAIRS (and caches the extraction if missing)
# survey year assumed per file: Cycle 2 = 2022 for all (inventory default); Cycle 1 round 1 = 2011, round 2 = 2014, round 3 = 2017 (as in step8_cycle1.R)
R2C <- c("CHL","GRC","ISR","LTU","NZL","SGP","SVN","TUR"); R3C <- c("ECU","HUN","KAZ","MEX","PER","USA")
sy_of <- function(file, cycle) if (cycle == 2) rep(2022, length(file)) else ifelse(file %in% R3C, 2017, ifelse(file %in% R2C, 2014, 2011))   # vectorised over files
EU <- c("AUT","BEL","CHE","CZE","DEU","DNK","ESP","EST","FIN","FRA","GBR","GRC","HRV","HUN","IRL","ITA","LTU","LVA","NLD","NOR","POL","PRT","SVK","SVN","SWE")

recover <- function(d, cy) {
  pr <- PAIRS[[paste0("c", cy)]]; sy <- sy_of(d$file, cy); B <- matrix(NA_real_, nrow(d), nrow(pr), dimnames = list(NULL, pr[, 1]))
  for (k in seq_len(nrow(pr))) { a <- if (toupper(pr[k, 2]) %in% names(d)) d[[toupper(pr[k, 2])]] else rep(NA_real_, nrow(d)); y <- if (toupper(pr[k, 3]) %in% names(d)) d[[toupper(pr[k, 3])]] else rep(NA_real_, nrow(d))
    ok <- !is.na(a) & !is.na(y) & a >= 0 & a <= 80 & y >= 1920 & y <= sy + 1 & (y - a) >= 1920 & (y - a) <= sy - 10   # plausibility: valid codes only, event not after the survey, birth year in a sane range
    B[ok, k] <- (y - a)[ok] }
  n <- rowSums(!is.na(B)); med <- apply(B, 1, function(v) if (all(is.na(v))) NA_real_ else median(v, na.rm = TRUE))
  spr <- apply(B, 1, function(v) if (sum(!is.na(v)) < 2) NA_real_ else diff(range(v, na.rm = TRUE)))
  d$n_src <- n; d$by_med <- med; d$by_rec <- ifelse(is.na(med), NA_real_, floor(med + 0.5)); d$spread <- spr; d$sy <- sy; d$age_rec <- d$sy - d$by_rec; d
}
# 5-year LFS bands: 16-19 = 1, 20-24 = 2, 25-29 = 3, ..., 55-59 = 9, 60-65 = 10
b5_of_age <- function(a) { r <- rep(NA_integer_, length(a)); r[!is.na(a) & a >= 16 & a <= 19] <- 1L; k <- !is.na(a) & a >= 20 & a <= 59; r[k] <- as.integer(floor((a[k] - 20) / 5)) + 2L; r[!is.na(a) & a >= 60 & a <= 65] <- 10L; r }
b10_of_age <- function(a) { r <- rep(NA_integer_, length(a)); r[!is.na(a) & a >= 16 & a <= 24] <- 1L; k <- !is.na(a) & a >= 25 & a <= 54; r[k] <- as.integer(floor((a[k] - 25) / 10)) + 2L; r[!is.na(a) & a >= 55 & a <= 65] <- 5L; r }
# constrained 5-year band: the 10-year band (AGEG10LFS) holds exactly two 5-year bands (2k-1, 2k); pick the one the recovered age falls in, or the nearer one if the recovered age is outside the 10-year band
b5_constrained <- function(b10, age_rec) { lo <- 2L * b10 - 1L; hi <- 2L * b10; b5 <- b5_of_age(age_rec); out <- ifelse(is.na(b10) | is.na(age_rec), NA_integer_, ifelse(!is.na(b5) & (b5 == lo | b5 == hi), b5, ifelse(!is.na(b5) & b5 < lo, lo, ifelse(!is.na(b5) & b5 > hi, hi, ifelse(age_rec < 16, lo, hi))))); as.integer(out) }

res <- bind_rows(lapply(c(2, 1), function(cy) { d <- readRDS(file.path(P, sprintf("stepD2_pairs_c%d.rds", cy))); recover(d, cy) }))
res <- res %>% mutate(age_true = ifelse(!is.na(AGE_R), AGE_R, NA_real_), diff_true = ifelse(!is.na(AGE_R) & !is.na(by_rec), (sy - AGE_R) - by_rec, NA_real_),
  b5_rec = b5_of_age(age_rec), b5_con = b5_constrained(AGEG10LFS, age_rec), b10_rec = b10_of_age(age_rec))
saveRDS(res, file.path(P, "stepD2_rec_resp.rds"))

# ---- (2) validation on every file with AGE_R, both cycles ----
val <- res %>% group_by(cycle, file) %>% filter(mean(!is.na(AGE_R)) > 0.9) %>% summarise(
  n = n(), survey_year_assumed = first(sy), pct_recovered = round(100 * mean(!is.na(by_rec)), 1), pct_2plus_sources = round(100 * mean(n_src >= 2), 1), mean_sources = round(mean(n_src), 2),
  pct_within1 = round(100 * mean(abs(diff_true) <= 1, na.rm = TRUE), 1), pct_exact_or_minus1 = round(100 * mean(diff_true %in% c(0, 1), na.rm = TRUE), 1), mean_diff = round(mean(diff_true, na.rm = TRUE), 2), sd_diff = round(sd(diff_true, na.rm = TRUE), 2),
  pct_b5_agree = round(100 * mean(b5_rec == AGEG5LFS, na.rm = TRUE), 1), pct_b10_agree = round(100 * mean(b10_rec == AGEG10LFS, na.rm = TRUE), 1),
  pct_b5_con_agree = round(100 * mean(b5_con == AGEG5LFS, na.rm = TRUE), 1), pct_spread0 = round(100 * mean(spread == 0, na.rm = TRUE), 1), spread_le2 = round(100 * mean(spread <= 2, na.rm = TRUE), 1), implied_sy_shift = round(-mean(diff_true, na.rm = TRUE)), .groups = "drop") %>% arrange(cycle, file)
write.csv(val, file.path(P, "stepD2_validation.csv"), row.names = FALSE)
options(width = 250); cat("=== VALIDATION on files with AGE_R (diff = (survey year - AGE_R) - recovered birth year) ===\n"); print(as.data.frame(val), row.names = FALSE)

# ---- (5) scan of every file (suppressed or not) ----
scan <- res %>% group_by(cycle, file) %>% summarise(n = n(), survey_year_assumed = first(sy), pct_AGE_R = round(100 * mean(!is.na(AGE_R)), 1), pct_AGEG5LFS = round(100 * mean(!is.na(AGEG5LFS)), 1), pct_AGEG10LFS = round(100 * mean(!is.na(AGEG10LFS)), 1),
  pct_recovered = round(100 * mean(!is.na(by_rec)), 1), pct_2plus = round(100 * mean(n_src >= 2), 1), mean_sources = round(mean(n_src), 2),
  spread_le2_of_multi = round(100 * mean(spread <= 2, na.rm = TRUE), 1),
  consistent_AGEG10LFS = round(100 * mean(b10_rec == AGEG10LFS, na.rm = TRUE), 1), consistent_AGEG5LFS = round(100 * mean(b5_rec == AGEG5LFS, na.rm = TRUE), 1),
  pct_assignable_b5 = round(100 * mean(!is.na(b5_con)), 1), .groups = "drop") %>%
  mutate(europe = file %in% EU, suppressed = pct_AGE_R < 50,
         verdict = case_when(!suppressed ~ "exact age available (validation sample)", pct_recovered >= 95 ~ "RECOVERABLE (>= 95% with a recovered birth year)", pct_recovered >= 50 ~ "PARTIAL (50-95%)", pct_recovered >= 10 ~ "POOR (10-50%)", TRUE ~ "NOT RECOVERABLE (< 10%)")) %>% arrange(desc(suppressed), cycle, desc(europe), file)
write.csv(scan, file.path(P, "stepD2_scan.csv"), row.names = FALSE)
cat("\n=== SCAN: suppressed files (AGE_R < 50% present), both cycles ===\n"); print(as.data.frame(scan %>% filter(suppressed)), row.names = FALSE)

# ---- (3) selection check, France (Cycle 2): recovered vs not recovered ----
sel_one <- function(d, label) { w <- d$SPFWT0; wm <- function(x) round(weighted.mean(x, w, na.rm = TRUE), 2)
  tibble(group = label, n = nrow(d), pct = round(100 * nrow(d) / nrow(d_all), 1), mean_PVNUM1 = wm(d$PVNUM1), mean_PVLIT1 = wm(d$PVLIT1), mean_YRSQUALC2 = wm(d$YRSQUALC2), pct_female = round(100 * wm(d$GENDER_R == 2), 1), pct_foreign_born = round(100 * wm(d$A2_Q03A == 2), 1),
         pct_age16_24 = round(100 * wm(d$AGEG10LFS == 1), 1), pct_age25_34 = round(100 * wm(d$AGEG10LFS == 2), 1), pct_age35_44 = round(100 * wm(d$AGEG10LFS == 3), 1), pct_age45_54 = round(100 * wm(d$AGEG10LFS == 4), 1), pct_age55_65 = round(100 * wm(d$AGEG10LFS == 5), 1)) }
d_all <- res %>% filter(file == "FRA", cycle == 2)
selFRA <- bind_rows(sel_one(d_all %>% filter(!is.na(by_rec)), "recovered"), sel_one(d_all %>% filter(is.na(by_rec)), "not recovered"), sel_one(d_all, "all"))
write.csv(selFRA, file.path(P, "stepD2_selection_FRA.csv"), row.names = FALSE); cat("\n=== SELECTION CHECK, France: respondents with / without a recovered birth year ===\n"); print(as.data.frame(selFRA), row.names = FALSE)
cat("\nFrance: recovered birth year vs AGEG10LFS (rows = AGEG10LFS, cols = band of recovered age; share of recovered):\n"); print(round(prop.table(table(AGEG10LFS = d_all$AGEG10LFS, rec_band10 = d_all$b10_rec), 1), 3))
cat("\nFrance: constrained 5-year band counts (all respondents / respondents in 5-year bands 3-7):\n"); print(table(d_all$b5_con, useNA = "ifany"))
cat("\nFrance: number of sources:\n"); print(table(d_all$n_src)); cat("France: spread among multi-source respondents:\n"); print(table(d_all$spread))
