# v6_build.R: the v6.0 / v6.1 data build (2 Oct 2026). One script that consolidates the stepD6 build (D3 PTR additions, D4 control additions, France birth-year recovery, parental-education imputations)
# and the b-1 income control (stepD7c). It estimates nothing. Writes
#   PIAAC/data/v6_cells.csv         one row per country x 5-year band (all candidate countries): every variable, PTR source counts (observed / spliced / interpolated), n_cells per country, rule flags
#   PIAAC/cache/v6_respondents.rds  respondents of the candidate countries: plausible values, 10 parental-education imputations, SPFWT0, senate weight, years of schooling
# and defines v6_cells(fixed_lag) so that thesis_main.Rmd can rebuild the cells under another treatment timing (robustness row R7).
# WINDOW switch (set `WINDOW <- "v6.1"` before sourcing, or the environment variable V6_WINDOW; default "v6.0": the headline since v6.2, v6.1 failed its gate; the main Rmd uses only "v6.0", the appendix A6 reads CELLS_V61):
#   "v6.0"  corrected headline: birth cohorts 1973-1997 (full 5-year bands 3-7); writes PIAAC/data/v6_cells.csv and PIAAC/cache/v6_respondents.rds (unchanged from the v6.0 run)
#   "v6.1"  respondents aged 25-59 at the survey = AGEG5LFS bands 3-9 (birth years 1963-1997, every band fully inside); writes PIAAC/data/v6_1_cells.csv and PIAAC/cache/v6_1_respondents.rds (bands 3-9)
# "legacy" preserves the original 1975-1995 exposure construction for reproduction only.
# Both windows can be built in one session: v6_cells(window = V6_WINDOWS[["v6.0"]]) gives the v6.0 cells (robustness row R9, the sample table against v6.0). The v6.1 amendment is in the project notes.
# Inputs produced earlier by archived scripts (see scripts/README.md): stepD3_ptr_new.csv (stepD3b), stepD4a_controls_new.csv (stepD4a), stepD2_rec_resp.rds (stepD2b), stepD6a_pared_imputed.rds (stepD6a), stepE5_pared_imputed.rds (stepE5).
source(file.path(Sys.getenv("THESIS_REPO", "C:/uni/PADOVA/Thesis/thesis-repo"), "analysis/scripts/stepD0_helpers.R"))   # sets P, PU, EXT; sources stepT1_primary_timing.R
V6_CACHE <- file.path(Sys.getenv("PIAAC_DIR", "C:/uni/PADOVA/Thesis/PIAAC"), "cache"); dir.create(V6_CACHE, showWarnings = FALSE, recursive = TRUE)
if (!exists("WINDOW")) WINDOW <- Sys.getenv("V6_WINDOW", "v6.0"); stopifnot(WINDOW %in% c("v6.0", "v6.1", "legacy"))
V6_REFERENCE_RULE <- Sys.getenv("V6_REFERENCE_RULE", "uniform2022"); stopifnot(V6_REFERENCE_RULE %in% c("uniform2022","country2023"))
V6_LAST_COHORT <- if (V6_REFERENCE_RULE == "country2023") 1998L else 1997L
V6_WINDOWS <- list(`v6.0` = 1973:V6_LAST_COHORT, `legacy` = 1975:1995, `v6.1` = 1963:V6_LAST_COHORT); V6_WINDOW <- V6_WINDOWS[[WINDOW]]   # union of country-specific nominal ranges; band construction uses each country's reference year
V6_BANDS <- list(`v6.0` = 3:7, `v6.1` = 3:9, `legacy` = 3:7)                                                    # AGEG5LFS bands whose respondents are written to the respondents file
V6_HEADLINE_BANDS <- 3:7
V6_MIN_RESP <- 30; V6_MIN_CELLS <- 3
V6_NEED <- c("ln_ptr", "ln_gdp_b1", "edu_spend", "unemp_rate")   # headline variables (a cell needs all of them)
cl6 <- function(x) ifelse(x >= 6, NA, x)
v6_clean_school_years <- function(x) ifelse(is.finite(x) & x >= 0 & x <= 25, x, NA_real_)

# ---- candidates: European Cycle 2 files with exact age or 5-year bands (France via the recovered birth year) -----------------------------------------------------------------
inv <- d0_inventory(); inv$res[inv$iso3c == "FRA"] <- "band5"; CAND <- inv$iso3c[inv$res %in% c("annual", "band5")]
V6_SURVEY_YEAR <- setNames(rep(2022L, length(CAND)), CAND)
if (WINDOW != "legacy" && V6_REFERENCE_RULE == "country2023") V6_SURVEY_YEAR[c("FRA", "PRT")] <- 2023L
v6_in_headline_cohort <- function(iso3c, birth_year) {
  sy <- unname(V6_SURVEY_YEAR[iso3c])
  !is.na(birth_year) & !is.na(sy) & birth_year >= sy - 49 & birth_year <= sy - 25
}
v6_age_band <- function(iso3c, birth_year) D0_B5$code[findInterval(unname(V6_SURVEY_YEAR[iso3c]) - birth_year, D0_B5$lo)]

# ---- respondents ----------------------------------------------------------------------------------------------------------------------------------------------------------
rr <- readRDS(file.path(P, "step7_respondents.rds")) %>% mutate(rowid = row_number())
imp <- bind_rows(readRDS(file.path(P, "stepE5_pared_imputed.rds")), readRDS(file.path(P, "stepD6a_pared_imputed.rds"))) %>% select(-iso3c, -pared_obs)
rec <- readRDS(file.path(P, "stepD2_rec_resp.rds")) %>% filter(file == "FRA", cycle == 2)
fra <- rr %>% filter(iso3c == "FRA"); stopifnot(nrow(fra) == nrow(rec), all(fra$PVNUM1 == rec$PVNUM1, na.rm = TRUE))
fra_age <- V6_SURVEY_YEAR[["FRA"]] - rec$by_rec
fra_b5 <- rep(NA_integer_, length(fra_age)); fra_b5[!is.na(fra_age) & fra_age >= 16 & fra_age <= 19] <- 1L
kf <- !is.na(fra_age) & fra_age >= 20 & fra_age <= 59; fra_b5[kf] <- as.integer(floor((fra_age[kf] - 20) / 5)) + 2L
fra_b5[!is.na(fra_age) & fra_age >= 60 & fra_age <= 65] <- 10L
flo <- 2L * rec$AGEG10LFS - 1L; fhi <- 2L * rec$AGEG10LFS
fra_band <- as.integer(ifelse(is.na(rec$AGEG10LFS) | is.na(fra_age), NA_integer_, ifelse(!is.na(fra_b5) & (fra_b5 == flo | fra_b5 == fhi), fra_b5, ifelse(!is.na(fra_b5) & fra_b5 < flo, flo, ifelse(!is.na(fra_b5) & fra_b5 > fhi, fhi, ifelse(fra_age < 16, flo, fhi))))))
rr$band_rec <- NA_integer_; rr$band_rec[rr$iso3c == "FRA"] <- fra_band
rr$birth_year <- ifelse(is.na(rr$AGE_R), NA, unname(V6_SURVEY_YEAR[rr$iso3c]) - rr$AGE_R); rr$birth_year[rr$iso3c == "FRA"] <- rec$by_rec   # approximate from interview age; event-derived for France; NA for band-only files
RESP <- rr %>% filter(iso3c %in% CAND, !is.na(SPFWT0), !is.na(PVNUM1)) %>% mutate(band = ifelse(iso3c == "FRA", band_rec, AGEG5LFS)) %>% filter(band %in% 1:10) %>%
  mutate(female = ifelse(cl6(GENDER_R) == 2, 1, 0), yrs = coalesce(v6_clean_school_years(YRSQUALC2_C), v6_clean_school_years(YRSQUALC2)), cell = paste(iso3c, band)) %>% filter(!is.na(female)) %>% inner_join(imp, "rowid") %>%
  select(iso3c, rowid, band, cell, birth_year, SPFWT0, female, yrs, starts_with("pared_imp"), matches("^PV(NUM|LIT|APS)[0-9]+$"))
NRESP <- RESP %>% count(iso3c, band, name = "n")

# ---- macro series, timing, cells --------------------------------------------------------------------------------------------------------------------------------------------
ptr_new <- read.csv(file.path(P, "stepD3_ptr_new.csv")); ctl <- d0_control_provenance(read.csv(file.path(P, "stepD4a_controls_new.csv")))
# 2026-10-21 provenance correction: WDI vintage 200104 shifted these prior-year
# observations forward. Preserve the original input file; reject only its known
# misassigned archive fills and let d0_macro apply the existing interpolation rule.
# Evidence: outputs/italy_ireland_credibility_audit_20261021/REPORT_v3.md,
# b5_archive_fill_audit.csv and v4_mechanical/validation_log.txt. DNK is outside
# the headline sample. An independently replaced observation must be reviewed
# rather than silently discarded by this historical correction.
PTR_REJECTED_200104 <- data.frame(iso3c = c("ITA", "ESP", "DNK"),
  year = c(1997L, 1997L, 1996L), val = c(11.1827878952, 17.2717628479, 9.9358))
ptr_bad_match <- match(paste(ptr_new$iso3c, ptr_new$year),
  paste(PTR_REJECTED_200104$iso3c, PTR_REJECTED_200104$year))
ptr_bad <- which(!is.na(ptr_bad_match) & ptr_new$src == "WDI archive")
stopifnot(all(abs(ptr_new$val[ptr_bad] - PTR_REJECTED_200104$val[ptr_bad_match[ptr_bad]]) < 1e-5))
# V6_PTR_ARCHIVE_CORRECTION=off (default on) reconstructs the pre-correction inputs. It exists only to re-run the historical validation gates (the 10 October and v6.27 reference
# values) on the original inputs; every production run uses the correction.
if (length(ptr_bad) && !identical(Sys.getenv("V6_PTR_ARCHIVE_CORRECTION"), "off")) ptr_new <- ptr_new[-ptr_bad, , drop = FALSE]
EX <- list(ptr = ptr_new, edu = ctl %>% filter(series == "edu") %>% select(iso3c, year, val, src), une = ctl %>% filter(series == "unemp") %>% select(iso3c, year, val, src, original_indicator))
MAC <- d0_macro(CAND, extra = EX); TIM <- t1_cohorts(t1_series(PU), sort(unique(unlist(V6_WINDOWS)))) %>% filter(iso3c %in% CAND); BIRTHS <- d0_births()
BIRTHS_LV <- read.csv(file.path(P, "step1_births_panel.csv")) %>% transmute(iso3c, year, births = births_wpp)   # births in levels (instrument of robustness row R10)
# primary-duration breaks (stepT12 / stepT11): post-break dummy = the cohort's mid-primary label is on or after the break year (CZE 1997, ESP 1996, IRL 1997, LVA 2007)
V6_BRK <- c(CZE = 1997, ESP = 1996, IRL = 1997, LVA = 2007)

# Annual treatment panel at b + m (or b + fixed_lag), income at b - 1, break dummies, the primary-school-age population instrument z_pp (R10: ln of the births of all cohorts enrolled in primary at the
# cohort's mid-primary label, stepT1 t1_primpop_instrument; NA where the timing or a birth year is missing) and the source flags of the series used.
v6_treat <- function(fixed_lag = NULL, mac = MAC, tim = TIM, births_lv = BIRTHS_LV) { t <- d0_treat(mac, tim, fixed_lag = fixed_lag)   # mac / tim / births_lv: Cycle 2 objects by default; the Cycle 1 build passes its own (v6.8)
  for (cn in names(V6_BRK)) t[[paste0("d_", tolower(cn))]] <- as.numeric(t$iso3c == cn & t$birth_year + t$m >= V6_BRK[[cn]])
  k <- !is.na(t$m) & !is.na(t$entry_age) & !is.na(t$duration); t$z_pp <- NA_real_; if (any(k)) t$z_pp[k] <- t1_primpop_instrument(births_lv, t[k, ])$z_pp; t }
# Band cells with every variable. `headline` = the cell has all headline variables, a PTR kept by the 60% rule and at least 30 respondents (the written rule). `window` = birth years of the window (default: the active one).
# age2 is used only by the separate historical ages-25-59 check; it is not a headline control.
# age2 = (cell mean age / 10)^2 at the band midpoint: the common quadratic in age of the v6.1 headline (the linear term is absorbed by the country trend).
v6_cells <- function(fixed_lag = NULL, need = V6_NEED, window = V6_WINDOW, ptr = "mid", survey_year = V6_SURVEY_YEAR, countries = CAND, nresp = NRESP, births = BIRTHS, treat = NULL) {   # ptr = "mean": ln of the mean PTR over the cohort's primary years (stepT1 t1_treat_mean) instead of the mid-primary value (exploration v6.6)
  # v6.8 (Cycle 1): survey_year (one number, or a vector named by country), countries, nresp (respondents by country and band), births and treat (a ready annual treatment panel) can be replaced; the defaults are the Cycle 2 objects, so the Cycle 2 cells are unchanged.
  tr <- if (is.null(treat)) v6_treat(fixed_lag) else treat; if (ptr == "mean") tr <- tr %>% left_join(t1_treat_mean(MAC, TIM %>% filter(!is.na(duration), !is.na(entry_year))) %>% select(iso3c, birth_year, ln_ptr_win), c("iso3c", "birth_year")) %>% mutate(ln_ptr = ln_ptr_win) %>% select(-ln_ptr_win)
  lnb <- births %>% rename(year = birth_year); sy_all <- if (length(survey_year) == 1) setNames(rep(survey_year, length(countries)), countries) else survey_year[countries]   # survey year of each country
  lnb_at <- function(iso, ys) { s <- lnb[lnb$iso3c == iso, ]; v <- s$ln_births[match(ys, s$year)]; if (anyNA(v)) NA_real_ else mean(v) }
  b <- d0_bands(tr, births, countries, D0_B5, window = window, survey_year = survey_year, extra = c("d_cze", "d_esp", "d_irl", "d_lva", "z_pp")) %>% left_join(nresp, c("iso3c", "band")) %>% mutate(n = ifelse(is.na(n), 0L, n), cell = paste(iso3c, band))
  # interpolation shares of the other series (cohort-year level, mean over the band's window years), and placebo births (whole band, 10 years earlier / later: T13)
  ex <- bind_rows(lapply(unique(sy_all), function(sy) bind_rows(lapply(seq_len(nrow(D0_B5)), function(i) { ys_full <- (sy - D0_B5$hi[i]):(sy - D0_B5$lo[i]); ys <- ys_full[ys_full %in% window]; if (length(ys) / length(ys_full) < HEAD_BAND_RULE) return(NULL)
    tr %>% filter(birth_year %in% ys, iso3c %in% names(sy_all)[sy_all == sy]) %>% group_by(iso3c) %>% summarise(band = D0_B5$code[i], gdp_interp_share = mean(gdp_b1_interp, na.rm = TRUE), gdp_school_interp_share = mean(gdp_interp, na.rm = TRUE), edu_interp_share = mean(edu_interp, na.rm = TRUE), unemp_interp_share = mean(unemp_interp, na.rm = TRUE), .groups = "drop") %>%
      rowwise() %>% mutate(lnb_lag10 = lnb_at(iso3c, ys_full - 10), lnb_lead10 = lnb_at(iso3c, ys_full + 10)) %>% ungroup() }))))
  b <- b %>% left_join(ex, c("iso3c", "band")) %>% mutate(age2 = ((age_lo + age_hi) / 2 / 10)^2, across(c(gdp_interp_share, edu_interp_share, unemp_interp_share), ~ ifelse(is.nan(.x), NA_real_, .x)),
    ptr_obs_share = 1 - ptr_interp_share - ptr_spliced_share, n_ptr_obs = ptr_obs_share * n_ptr, n_ptr_spliced = ptr_spliced_share * n_ptr, n_ptr_interp = ptr_interp_share * n_ptr)
  ok <- b$keep & b$n >= V6_MIN_RESP; for (v in setdiff(need, "ln_ptr")) ok <- ok & !is.na(b[[v]]); b$headline <- ok
  b %>% group_by(iso3c) %>% mutate(n_cells = sum(headline)) %>% ungroup() %>% mutate(in_sample = headline & n_cells >= V6_MIN_CELLS)
}
CELLS <- v6_cells(); CELLS_V60 <- if (WINDOW == "v6.0") CELLS else v6_cells(window = V6_WINDOWS[["v6.0"]]); CELLS_V61 <- if (WINDOW == "v6.1") CELLS else v6_cells(window = V6_WINDOWS[["v6.1"]])   # both windows (appendix A6: v6.1 first stage only)

# ---- senate weights and outputs -------------------------------------------------------------------------------------------------------------------------------------
# w = SPFWT0 / sum(SPFWT0 within country), summed over all eligible respondents of the country (ages 16-65, the stepD8b normalisation; the same fixed column in v6.0 and v6.1): every country has total weight 1. Used in every stage and row.
RESP$w_senate <- RESP$SPFWT0 / ave(RESP$SPFWT0, RESP$iso3c, FUN = sum); i <- RESP$cell %in% CELLS$cell[CELLS$in_sample]
OUT <- if (WINDOW == "legacy") c(cells = "v6_21_legacy_cells.csv", resp = "v6_21_legacy_respondents.rds") else if (WINDOW == "v6.0") c(cells = "v6_cells.csv", resp = "v6_respondents.rds") else c(cells = "v6_1_cells.csv", resp = "v6_1_respondents.rds")
# Saved outputs. The build always runs in memory. Since v6.33 an ordinary run does NOT overwrite the saved files: it checks that the rebuilt cells, provenance and respondents equal them and stops if they differ.
# Refresh explicitly with REFRESH_DATA <- TRUE (the main Rmd sets it from V6_REFRESH_DATA=on) or the environment variable V6_REFRESH_DATA=on; files that do not exist yet are written. V6_NO_WRITE (set by scripts that only read the build) skips both the check and the write.
if (!isTRUE(get0("V6_NO_WRITE"))) {
  RESP_OUT <- if (WINDOW %in% c("v6.0", "legacy")) RESP else RESP %>% filter(band %in% V6_BANDS[[WINDOW]])
  paths <- c(cells = file.path(P, OUT[["cells"]]), prov = file.path(P, "v6_controls_provenance.csv"), resp = file.path(V6_CACHE, OUT[["resp"]]))
  csv_text <- function(x) { f <- tempfile(fileext = ".csv"); on.exit(unlink(f)); write.csv(x, f, row.names = FALSE); unname(tools::md5sum(f)) }
  refresh <- isTRUE(get0("REFRESH_DATA", ifnotfound = FALSE)) || identical(Sys.getenv("V6_REFRESH_DATA"), "on")
  if (refresh || !all(file.exists(paths))) {
    write.csv(ctl, paths[["prov"]], row.names = FALSE); write.csv(CELLS, paths[["cells"]], row.names = FALSE); saveRDS(RESP_OUT, paths[["resp"]])
    message("v6_build [", WINDOW, "]: saved files ", if (refresh) "refreshed (explicit)" else "created (missing)", ": ", paste(basename(paths), collapse = ", "))
  } else {
    same <- c(cells = identical(unname(tools::md5sum(paths[["cells"]])), csv_text(CELLS)), prov = identical(unname(tools::md5sum(paths[["prov"]])), csv_text(ctl)), resp = isTRUE(all.equal(readRDS(paths[["resp"]]), RESP_OUT, check.attributes = FALSE)))
    if (!all(same)) stop("v6_build [", WINDOW, "]: the rebuilt data differ from the saved file(s): ", paste(basename(paths)[!same], collapse = ", "), ". Nothing was overwritten. If the change is intended, rerun with V6_REFRESH_DATA=on (explicit refresh).")
    message("v6_build [", WINDOW, "]: rebuilt data equal the saved files (not rewritten)")
  }
}
message("v6_build [", WINDOW, "]: ", n_distinct(CELLS$iso3c[CELLS$in_sample]), " countries, ", sum(CELLS$in_sample), " cells, N = ", sum(i), "; rule: ", paste(sort(unique(CELLS$iso3c[CELLS$headline & !CELLS$in_sample])), collapse = " "), " have 1-2 headline cells")
