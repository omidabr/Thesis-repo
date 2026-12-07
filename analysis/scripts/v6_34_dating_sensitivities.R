# v6_34_dating_sensitivities.R (19 Oct 2026, v6.34): the v6.28 dating and coverage sensitivities of appendix A8 recomputed on the v6.34 native-born headline sample (respondents born in the survey country,
# fixed native-born weights; the project notes). Derived from analysis/scripts/v6_28_dating_sensitivities.R, which stays the full-resident runner of the v6.32 record
# (outputs/appendix/a8_dating_sensitivities.csv; it needs a v6.33 state). In every stage the scenario construction is first verified on the FULL resident population against the 10 October / v6.32 values
# (the reproduction gate, unchanged), then the population is switched to the native-born one (v634_use("native"): native-born counts for the 30-respondent rule, native-born weights) and the same scenario is estimated.
# Each scenario's own build defines its eligible universe (as before): the c2023 build rebuilds France's bands, so its weights are computed on that build's eligible records.
# Output: outputs/appendix/a8_dating_sensitivities_native.csv; stage files in logs/v6_34_dating/ (the v6.28 files in logs/v6_28_dating/ are not touched).
#
# ---- the v6.28 header follows ----
# v6_28_dating_sensitivities.R (16 Oct 2026; amendment "v6.28" in the project notes, fixed before estimation).
# v6.32 (17 Oct 2026): the sensitivities are recomputed with the cell-clustered headline (country x age-band cell, t(cells - 1) of each sample; the country-clustered Wald interval of v6.31 is written beside it as the comparison: columns df_ctry, ci_ctry_lo, ci_ctry_hi, se_ctry, F_ctry).
# Recomputes the two dating sensitivities of 10 October with the v6.27 headline inference (country clustering, 12 clusters, t(11), paired plausible values / imputations
# pooled by Rubin's rules, pooled AR inversion): (1) France and Portugal dated with 2023 as the reference year, France's recovered bands rebuilt; (2) the Irish 1990 fallback lag.
# v6.31 (16 Oct 2026): the sensitivities are now estimated with the PTR in levels (TREAT = "ptr_level", Wald interval as the main inference, AR set as a check). The 10 October point estimates, which are log-PTR values, are still reproduced first (under
# with_treat("ln_ptr", ...), pi and the three betas to 1e-9), then the same samples are re-estimated in levels; the headline stage is checked against the main file's levels headline and, under the log PTR, against the v6.27 values.
# Nothing in the headline changes. The script estimates only; no cached build is written (V6_NO_WRITE). Each stage runs in its own R session:
#   Rscript v6_34_dating_sensitivities.R            all stages in order (child sessions), then the combined CSV (v6.34; the stage names below are the same)
#   Rscript v6_28_dating_sensitivities.R headline   reproduce the Table A8 headline row (stop if it differs)
#   Rscript v6_28_dating_sensitivities.R irl        Irish fallback check
#   Rscript v6_28_dating_sensitivities.R c2023      2023 France/Portugal check
#   Rscript v6_28_dating_sensitivities.R full      full-coverage check (task D, addendum to v6.28)
#   Rscript v6_28_dating_sensitivities.R combine    write outputs/appendix/a8_dating_sensitivities.csv
args <- commandArgs(trailingOnly = TRUE); stage <- if (length(args)) args[1] else "all"
REPO <- Sys.getenv("THESIS_REPO", "C:/uni/PADOVA/Thesis/thesis-repo"); PIAAC <- Sys.getenv("PIAAC_DIR", "C:/uni/PADOVA/Thesis/PIAAC")
TMP <- file.path(REPO, "logs", "v6_34_dating"); dir.create(TMP, showWarnings = FALSE, recursive = TRUE)
OUT_CSV <- file.path(REPO, "outputs/appendix/a8_dating_sensitivities_native.csv")
.libPaths(c(file.path(Sys.getenv("LOCALAPPDATA"), "R/win-library/4.6"), file.path(Sys.getenv("LOCALAPPDATA"), "R/win-library/4.4"), .libPaths()))

if (stage == "all") {
  rs <- file.path(R.home("bin"), "Rscript.exe"); self <- file.path(REPO, "analysis/scripts/v6_34_dating_sensitivities.R")
  for (s in c("headline", "irl", "c2023", "full", "combine")) { cat("\n===== stage:", s, "=====\n"); st <- system2(rs, c(shQuote(self), s)); if (st != 0) stop("stage ", s, " failed (status ", st, "); stopping.") }
  quit(save = "no")
}

OLD <- list(  # 10 October values, two-way clustering (logs/data_alignment_audit_20261010/*.csv)
  c2023 = list(pi = 0.531262786813746, N = 23488, cells = 49, countries = 12, lost = 153, beta = c(NUM = -22.0805539709752, LIT = -23.4280650551009, APS = -22.7568447412855),
               F_tw = 23.4163848784609, se_beta = c(NUM = 14.9980238085781, LIT = 12.0931003460269, APS = 11.7722603079508), AR = c(NUM = "[-68.2, 46.4]", LIT = "[-66.8, 20.6]", APS = "[-59.6, 13.3]")),
  irl = list(pi = 0.572988655245504, N = 23641, cells = 49, countries = 12, lost = 0, beta = c(NUM = -22.4699767979924, LIT = -24.8881781873438, APS = -25.2840996588247),
             F_tw = 51.4022325843592, se_beta = c(NUM = 12.8405872144278, LIT = 10.9084881817006, APS = 11.4486375669088), AR = c(NUM = "[-65.7, 21.4]", LIT = "[-64.7, 13.8]", APS = "[-61.2, 9.8]")))
OLD$full <- list(pi = 0.58502053477487, N = 17720, cells = 37, countries = 8, lost = 23641 - 17720, beta = c(NUM = -18.5793348120545, LIT = -21.8956075973166, APS = -25.4370721709187),
                 F_tw = 45.2160264872924, se_beta = c(NUM = 12.5300346966003, LIT = 12.6136784961345, APS = 12.0006184077834), AR = c(NUM = "[-58.9, 29.9]", LIT = "[-65.2, 25.9]", APS = "[-62.7, 12.9]"))
HEAD_LOG <- list(beta = -22.84, se = 29.10, ar_lo = -92.7, ar_hi = 33.9, F = 29.4)   # v6.32: the log-PTR headline with cell clustering (logs/results-20261016.csv, A7 rows: SE cell 29.100618, AR cell [-92.7, 33.9], F cell 29.4); v6.27 to v6.31 country values were 24.69, [-77.6, 41.7], 29.9

if (stage == "combine") {
  suppressPackageStartupMessages(library(dplyr))
  a <- readRDS(file.path(TMP, "c2023.rds"))$res; b <- readRDS(file.path(TMP, "irl.rds"))$res; f <- readRDS(file.path(TMP, "full.rds"))$res; h <- readRDS(file.path(TMP, "headline.rds"))
  out <- bind_rows(a, b, f); dir.create(dirname(OUT_CSV), showWarnings = FALSE, recursive = TRUE)
  out$headline_check <- sprintf("native headline reproduced: beta %.4f SE %.4f AR [%.4f, %.4f] F %.4f; full-resident headline reproduced in the same stage", h$beta, h$se_h, h$ar_lo, h$ar_hi, h$F_h)
  write.csv(out, OUT_CSV, row.names = FALSE, na = ""); cat("written", OUT_CSV, nrow(out), "rows
"); quit(save = "no")
}

suppressPackageStartupMessages(library(dplyr))
load(file.path(PIAAC, "cache/v6_main_state.RData"))
stopifnot(CL_HEAD == "cell", DOC_VERSION == "6.34", exists("SAMPLE_ID"), SAMPLE_ID == "native", Sys.getenv("V6_ARPOOL_CACHE", "on") != "off")
reference <- D0; reference_full <- D_FULL                     # v6.34: the native-born headline and the full resident sample of the saved state
TREAT <- "ptr_level"                                   # the state does not carry TREAT; the levels are the headline since v6.30 (the log-PTR reproduction below runs under with_treat("ln_ptr"))
if (stage == "c2023") Sys.setenv(V6_REFERENCE_RULE = "country2023")   # the same switch the 10 October rebuild amounted to; verified below against the logged cells
setwd(DATA_ROOT); WINDOW <- "v6.0"; V6_NO_WRITE <- TRUE
source(file.path(PROJECT_ROOT, "analysis/scripts/v6_build.R"))
source(file.path(PROJECT_ROOT, "analysis/scripts/v6_34_sample.R")); V634 <- v634_populations(RESP)   # both populations of this build (the c2023 build has its own French bands)
AR_CHK_ENV$rows <- list()
near <- function(a, b, tol = 1e-7) all(abs(a - b) < tol * pmax(1, abs(b)))
PTR_CORR_ON <- !identical(Sys.getenv("V6_PTR_ARCHIVE_CORRECTION"), "off")

# ---- stage "headline": Table A8 headline row (appendix does the same call), checked against the logged values --------------------------------------------------------------------
if (stage == "headline") {
  v634_use("full"); HCF <- CELLS %>% filter(in_sample); stopifnot(identical(sort(mk_data(HCF)$rowid), sort(reference_full$rowid)))
  rl <- with_treat("ln_ptr", rob("Headline (R0), log PTR", HCF))              # full resident gate: the v6.27 log-PTR headline (cell clustering) is still reproduced
  # 21 Oct 2026: the v6.27 log-PTR values are historical, pre-correction numbers. They are enforced on the ORIGINAL inputs (V6_PTR_ARCHIVE_CORRECTION=off); with the corrected inputs only the AR set shape is required here.
  if (!PTR_CORR_ON) stopifnot(round(rl$beta, 2) == HEAD_LOG$beta, round(rl$se_h, 2) == HEAD_LOG$se, round(rl$ar_lo, 1) == HEAD_LOG$ar_lo, round(rl$ar_hi, 1) == HEAD_LOG$ar_hi, round(rl$F_h, 1) == HEAD_LOG$F)
  stopifnot(rl$ar_ok == 1)
  rf <- rob("Headline (R0), full resident", HCF)
  stopifnot(near(rf$beta, RES4_FULL$NUM$iv$b, 1e-9), near(rf$se_h, RES4_FULL$NUM$iv$se_h, 1e-9), near(rf$F_h, HEAD_FS_FULL$F_h, 1e-9))
  cat("FULL-RESIDENT HEADLINE REPRODUCED (log PTR and levels)\n")
  v634_use("native"); HCN <- CELLS %>% filter(in_sample); stopifnot(identical(sort(mk_data(HCN)$rowid), sort(reference$rowid)), identical(sort(HCN$cell), sort(HC$cell)))
  r <- rob("Headline (R0)", HCN)
  cat(sprintf("Native-born headline (levels): beta %.4f  SE %.4f  Wald [%.4f, %.4f]  AR [%.4f, %.4f]  F %.4f\n", r$beta, r$se_h, r$ci_lo, r$ci_hi, r$ar_lo, r$ar_hi, r$F_h))
  stopifnot(near(r$beta, RES4$NUM$iv$b, 1e-9), near(r$se_h, RES4$NUM$iv$se_h, 1e-9), near(r$F_h, HEAD_FS$F_h, 1e-9), r$ar_ok == 1)
  saveRDS(r, file.path(TMP, "headline.rds")); cat("HEADLINE REPRODUCED\n"); quit(save = "no")
}

# ---- the scenarios: built first on the FULL resident population (the reproduction gate), then rebuilt on the native-born population -------------------------------------------
build_scenario <- function(reference) {   # returns list(cells, D, scen, lab, moved); `reference` = the headline data of the active population
moved <- NULL
if (stage == "irl") {
  k <- TIM$iso3c == "IRL" & TIM$birth_year == 1990
  stopifnot(sum(k) == 1, TIM$consistency[k] == "none", TIM$m[k] == 8.5)
  lag <- TIM$m; lag[k] <- 9.5
  cells <- v6_cells(treat = v6_treat(fixed_lag = lag)) %>% filter(in_sample)
  scen <- "irl"; lab <- "Irish fallback lag 9.5 instead of 8.5 (cohort 1990)"
  chg <- inner_join(CELLS %>% filter(in_sample), cells, c("iso3c", "band"), suffix = c("_h", "_d"))
  moved <- chg %>% filter(abs(ln_ptr_h - ln_ptr_d) > 1e-12 | abs(ptr_level_h - ptr_level_d) > 1e-12 | abs(edu_spend_h - edu_spend_d) > 1e-12 | abs(unemp_rate_h - unemp_rate_d) > 1e-12)
  stopifnot(nrow(moved) == 1, moved$iso3c == "IRL", moved$band == 4)
  D <- mk_data(cells); stopifnot(identical(sort(D$rowid), sort(reference$rowid)))
} else if (stage == "c2023") {
  # rebuild as the 10 October script did: window 1973:1998, France and Portugal 2023, French bands from the 2023 age, headline bands 3-7
  sy <- setNames(rep(2022, length(CAND)), CAND); sy[c("FRA", "PRT")] <- 2023
  stopifnot(V6_REFERENCE_RULE == "country2023", identical(unname(V6_SURVEY_YEAR[c("FRA", "PRT")]), c(2023L, 2023L)), all(V6_SURVEY_YEAR[setdiff(CAND, c("FRA", "PRT"))] == 2022L))
  cells <- v6_cells(window = 1973:1998, survey_year = sy) %>% filter(in_sample, band %in% 3:7)
  cells_default <- CELLS %>% filter(in_sample, band %in% 3:7)
  stopifnot(identical(sort(cells$cell), sort(cells_default$cell)), isTRUE(all.equal(cells %>% arrange(cell) %>% pull(ln_ptr), cells_default %>% arrange(cell) %>% pull(ln_ptr))))   # country2023 switch = the 10 October cells (same population)
  scen <- "c2023"; lab <- "France and Portugal dated 2023 (France's bands rebuilt)"
  D <- mk_data(cells)
} else if (stage == "full") {
  # the 10 October rule (archived: analysis/data_build/2026-10_superseded/v6_22_full_coverage_sensitivity.R): headline cells whose five birth years all have every headline variable; then the three-cell country rule
  H <- CELLS %>% filter(in_sample); stopifnot(identical(sort(reference$rowid), sort(mk_data(H)$rowid)))
  ann <- v6_treat() %>% left_join(BIRTHS, c("iso3c", "birth_year")); need <- c("ln_births", V6_NEED)
  support <- H %>% select(iso3c, band, cell, age_lo, age_hi) %>% rowwise() %>% mutate(birth_year = list((V6_SURVEY_YEAR[[iso3c]] - age_hi):(V6_SURVEY_YEAR[[iso3c]] - age_lo))) %>% ungroup() %>% tidyr::unnest(birth_year) %>%
    left_join(ann, c("iso3c", "birth_year")) %>% group_by(iso3c, band, cell) %>% summarise(n_years = n(), complete_years = sum(complete.cases(pick(all_of(need)))), .groups = "drop")
  cells <- H %>% left_join(support %>% select(cell, complete_years), "cell") %>% mutate(full_coverage = n_years == 5 & complete_years == 5) %>% group_by(iso3c) %>%
    mutate(full_cells_country = sum(full_coverage), sensitivity_sample = full_coverage & full_cells_country >= V6_MIN_CELLS) %>% ungroup() %>% filter(sensitivity_sample)
  if (identical(SAMPLE_ID, "full")) stopifnot(nrow(cells) == 37, n_distinct(cells$iso3c) == 8)
  scen <- "full"; lab <- "Full-coverage cells (five complete years), three-cell rule"
  D <- mk_data(cells)
} else stop("unknown stage ", stage)
list(cells = cells, D = D, scen = scen, lab = lab, moved = moved) }
v634_use("full"); SF <- build_scenario(reference_full); scen <- SF$scen

# ---- reproduce the 10 October point estimates and counts BEFORE any inference (full resident population: the gate) ------------------------------------------------------------
D <- SF$D; o <- OLD[[scen]]; common <- length(intersect(D$rowid, reference_full$rowid))
fs0 <- with_treat("ln_ptr", fs_row(D)); iv0 <- with_treat("ln_ptr", sapply(c("NUM", "LIT", "APS"), function(dm) pool_fit(D, dm)$b))
cat(sprintf("[%s] (log PTR, 10 October reproduction) countries %d cells %d N %d common %d lost %d | pi %.9f | beta NUM %.6f LIT %.6f APS %.6f\n", scen, fs0$G, fs0$cells, nrow(D), common, nrow(reference) - common, fs0$pi, iv0[1], iv0[2], iv0[3]))
stopifnot(fs0$G == o$countries, fs0$cells == o$cells, nrow(D) == o$N, nrow(reference_full) - common == o$lost)   # counts do not depend on the PTR: enforced in every mode
if (!PTR_CORR_ON) stopifnot(near(fs0$pi, o$pi, 1e-9), near(unname(iv0), unname(o$beta), 1e-9))
if (!PTR_CORR_ON) cat("10 OCTOBER POINT ESTIMATES AND COUNTS REPRODUCED under the log PTR on the full resident population, ORIGINAL inputs (pi and three betas to 1e-9 relative)\n") else cat("10 OCTOBER COUNTS REPRODUCED; the 10 October point estimates are pre-correction values, enforced with V6_PTR_ARCHIVE_CORRECTION=off (outputs/ptr_correction_refresh_20261021)\n")
gate_full <- list(countries = fs0$G, cells = fs0$cells, N = nrow(D))
# ---- v6.34: the same scenario on the native-born population (native-born counts for the 30-respondent and three-cell rules, native-born weights) ----------------------------------
v634_use("native"); SN <- build_scenario(reference); cells <- SN$cells; D <- SN$D; lab <- SN$lab; moved <- SN$moved
stopifnot(all(D$birthplace == "native"), !anyDuplicated(D$rowid)); common <- length(intersect(D$rowid, reference$rowid))
fs0 <- with_treat("ln_ptr", fs_row(D))                                       # log-PTR first stage of the native scenario (recorded, as the v6.28 columns pi_log / F_log)
cat(sprintf("[%s] native-born: countries %d cells %d N %d common with the native headline %d lost %d (full gate: countries %d cells %d N %d)\n", scen, n_distinct(D$iso3c), n_distinct(D$cell), nrow(D), common, nrow(reference) - common, gate_full$countries, gate_full$cells, gate_full$N))
fs1 <- fs_row(D); iv1 <- sapply(c("NUM", "LIT", "APS"), function(dm) pool_fit(D, dm)$b)       # levels
cat(sprintf("[%s] native-born (PTR in levels) pi %.6f F %.3f | beta NUM %.6f LIT %.6f APS %.6f\n", scen, fs1$pi, fs1$F_h, iv1[1], iv1[2], iv1[3]))

# ---- inference with the headline's own functions -------------------------------------------------------------------------------------------------------------------------------
hdr <- readRDS(file.path(TMP, "headline.rds"))
rn <- rob(lab, cells)                                                      # numeracy row exactly as Table A8 builds it
stopifnot(near(rn$beta, iv1[["NUM"]], 1e-9), near(rn$pi, fs1$pi, 1e-9))
res <- bind_rows(lapply(c("NUM", "LIT", "APS"), function(dm) {
  iv <- pool_fit(D, dm); df <- fs1$ncl - 1; ci <- wald_ci(iv$b, iv$se_h, df); dfc <- fs1$G - 1; cic <- wald_ci(iv$b, iv$se_ctry, dfc); P <- ar_parts(D, dm, label = paste("A8 dating", scen)); a <- ar_set(P); cmp <- attr(a, "components")
  steps <- sum(vapply(seq_len(nrow(cmp)), function(i) sum(P$grid >= cmp$lo[i] & P$grid <= cmp$hi[i]), numeric(1)))
  data.frame(sample = "native", headline_N = nrow(reference), scenario = scen, label = lab, domain = dm, countries = fs1$G, cells = fs1$cells, df_res = rn$df_res, N = nrow(D), common_with_headline = common, lost_headline_respondents = nrow(reference) - common,
             pi = fs1$pi, se_pi = fs1$se_h, F_h = fs1$F_h, F_ctry = fs1$F_ctry, pi_log = fs0$pi, F_log = fs0$F_h, beta = iv$b, se_h = iv$se_h, se_ctry = iv$se_ctry, df = df, ci_lo = ci[["lo"]], ci_hi = ci[["hi"]], p = 2 * pt(-abs(iv$b / iv$se_h), df), clusters = fs1$ncl, df_ctry = dfc, ci_ctry_lo = cic[["lo"]], ci_ctry_hi = cic[["hi"]], ar_lo = unname(a["lo"]), ar_hi = unname(a["hi"]), ar_ok = unname(a["bounded"]), AR = fmt_ar(a),
             n_components = nrow(cmp), grid_points = steps, zero_in_set = ar_contains_zero(a), sd = sd_pv(D, dm), ptr20_22_sd = iv$b * DPTR / sd_pv(D, dm),
             old_two_way_F = NA_real_, old_two_way_se_beta = NA_real_, old_two_way_AR = NA_character_,   # v6.34: the 10 October two-way values are full-resident log-PTR records (logs/v6_28_dating, a8_dating_sensitivities.csv), not native-born values
             full_gate_countries = gate_full$countries, full_gate_cells = gate_full$cells, full_gate_N = gate_full$N)
}))
ARC <- do.call(rbind, AR_CHK_ENV$rows); print(ARC); stopifnot(all(ARC$pass))
stopifnot(near(res$beta[res$domain == "NUM"], rn$beta), near(res$se_h[res$domain == "NUM"], rn$se_h), near(res$ar_lo[res$domain == "NUM"], rn$ar_lo), near(res$ar_hi[res$domain == "NUM"], rn$ar_hi), near(res$F_h[1], rn$F_h), near(res$ci_lo[res$domain == "NUM"], rn$ci_lo), near(res$ci_hi[res$domain == "NUM"], rn$ci_hi))
if (scen == "irl") res <- cbind(res, data.frame(moved_cell = paste(moved$iso3c, moved$band), moved_ln_ptr_headline = moved$ln_ptr_h, moved_ln_ptr_new = moved$ln_ptr_d, moved_ptr_headline = moved$ptr_level_h, moved_ptr_new = moved$ptr_level_d, moved_edu_spend_headline = moved$edu_spend_h, moved_edu_spend_new = moved$edu_spend_d,
                                                moved_unemp_headline = moved$unemp_rate_h, moved_unemp_new = moved$unemp_rate_d))
res$ar_check_pass <- all(ARC$pass); res$ar_checks_n <- nrow(ARC)
print(res %>% select(scenario, domain, N, pi, F_h, beta, se_h, ci_lo, ci_hi, AR, zero_in_set), row.names = FALSE)
write.csv(ARC, file.path(TMP, paste0("ar_check_", scen, ".csv")), row.names = FALSE)
saveRDS(list(res = res, rob = rn), file.path(TMP, paste0(scen, ".rds")))
