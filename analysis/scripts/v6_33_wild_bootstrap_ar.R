# v6_33_wild_bootstrap_ar.R (17 Oct 2026): conditional null-imposed wild cluster bootstrap-t Anderson-Rubin checks (appendix A15). Pooled Wald stays the main inference; nothing here changes it.
# Usage (repository root):  Rscript analysis/scripts/v6_33_wild_bootstrap_ar.R [--recompute] [--no-validate]
#   default      baseline verification and cheap validation always run; the 60 bootstrap runs and the draw-level validation are REUSED from the cache when the input key is unchanged (data, settings, code and package versions),
#                and recomputed when it differs. Nothing stale is reused silently.
#   --recompute  ignore the cache and rerun all 60 bootstraps and the draw-level validation.
# Reads the saved main state (PIAAC/cache/v6_main_state.RData, written by thesis_main.Rmd); writes (v6.34: the paths depend on the population of the saved state, SAMPLE_ID)
#   native (v6.34 headline):  outputs/appendix/a15_wild_bootstrap_ar_native.csv and outputs/wild_bootstrap_native/
#   full (v6.33 record; a state without SAMPLE_ID is the v6.33 full-resident state):  outputs/appendix/a15_wild_bootstrap_ar.csv and outputs/wild_bootstrap_full/
#   CSV: one row per outcome x clustering x pair (60 rows), p-values conditional on the pair; folder: {settings.json, validation_checks.csv, baseline_verification.csv, descriptive_summary.csv, session_info.txt}
#   PIAAC/cache/wcb_ar_<key>.rds                                   cache (respondent-free: only statistics and the bootstrap t distributions)
args <- commandArgs(trailingOnly = TRUE); RECOMPUTE <- "--recompute" %in% args; DO_VALIDATE <- !("--no-validate" %in% args)
REPO <- Sys.getenv("THESIS_REPO", "C:/uni/PADOVA/Thesis/thesis-repo"); CACHE <- file.path(Sys.getenv("PIAAC_DIR", "C:/uni/PADOVA/Thesis/PIAAC"), "cache")
.libPaths(c(file.path(Sys.getenv("LOCALAPPDATA"), "R/win-library/4.6"), .libPaths()))
suppressPackageStartupMessages({library(dplyr); library(fixest); library(fwildclusterboot); library(jsonlite)})
load(file.path(CACHE, "v6_main_state.RData"))       # D0, dd, CTL_H, FE_T, NPV, DOMS, RES4, HEAD_FS, CL_HEAD, ncl ... (the headline objects of the last main render)
if (!exists("SAMPLE_ID")) SAMPLE_ID <- "full"       # v6.34: a state without SAMPLE_ID is the v6.33 full-resident state
stopifnot(SAMPLE_ID %in% c("native", "full"))
OUT_DIR <- file.path(REPO, if (SAMPLE_ID == "native") "outputs/wild_bootstrap_native" else "outputs/wild_bootstrap_full"); dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
OUT_CSV <- file.path(REPO, if (SAMPLE_ID == "native") "outputs/appendix/a15_wild_bootstrap_ar_native.csv" else "outputs/appendix/a15_wild_bootstrap_ar.csv"); dir.create(dirname(OUT_CSV), showWarnings = FALSE, recursive = TRUE)
message("population of the saved state: ", SAMPLE_ID)
source(file.path(REPO, "analysis/scripts/v6_33_wcb_lib.R"))
stopifnot(identical(CTL_H, WCB_CTL), identical(FE_T, "iso3c + iso3c[tr]"), NPV == 10, setequal(names(DOMS), WCB_SETTINGS$domains))
chk <- list(); add <- function(group, check, expected, actual, tol, note = "") { ok <- if (is.numeric(expected)) isTRUE(all(abs(expected - actual) <= tol)) else identical(expected, actual)
  chk[[length(chk) + 1]] <<- data.frame(group = group, check = check, expected = paste(format(expected, digits = 10), collapse = " "), actual = paste(format(actual, digits = 10), collapse = " "), tolerance = tol, pass = ok, note = note, stringsAsFactors = FALSE)
  if (!ok) message("CHECK FAILED: ", group, " / ", check); invisible(ok) }

# ---- 1. Baseline: the intended specification against the actual files and objects ------------------------------------------------------------------------------------------------------------------
src <- readLines(file.path(REPO, "analysis/thesis_main.Rmd"), warn = FALSE)
has <- function(rx) any(grepl(rx, src))
add("spec_source", "TREAT is the PTR in levels", TRUE, has('^TREAT <- "ptr_level"'), 0)
add("spec_source", "headline clustering is the country x age-band cell", TRUE, has('^CL_HEAD <- "cell"'), 0)
add("spec_source", "cluster count read from the estimation sample (ncl)", TRUE, has("^ncl <- function\\(D, cl = CL_HEAD\\)"), 0)
add("spec_source", "Wald interval uses qt(.975, df) with df = clusters - 1", TRUE, has("^wald_ci <- function\\(b, se, df\\).*qt\\(\\.975, df\\)"), 0)
add("spec_source", "instrument is ln births", TRUE, has("~ ln_births \\+ %s \\| %s"), 0)
add("spec_source", "plausible values pooled by Rubin's rules over NPV = 10", TRUE, has("rb <- function\\(v\\) sqrt\\(mean\\(v\\) \\+ \\(1 \\+ 1 / NPV\\) \\* var\\(bs\\)\\)"), 0)
# v6.34: the expected baseline depends on the population. Native: since the 21 October PTR archive correction the independent reference outputs/reference/corrected_reference.csv (own implementation validated on the original inputs against outputs/native_born_domains_20261019/native_born_results.csv; before that the latter, run 19 October before the
# implementation), the fresh refit must agree with it to 1e-8. Full: the v6.33 values (4 decimals), as before.
if (SAMPLE_ID == "native") {
  NREF <- read.csv(file.path(REPO, "outputs/reference/corrected_reference.csv")); stopifnot(identical(NREF$domain, c("NUM", "LIT", "APS")))   # 21 Oct 2026: independent reference for the corrected PTR inputs (own 2SLS, no fixest; validated on the original inputs against native_born_domains_20261019/native_born_results.csv, see independent_reference_log.txt)
  EXP <- data.frame(dom = NREF$domain, b = NREF$beta, se = NREF$se_cell); EXP_N <- unique(NREF$N); EXP_F <- unique(NREF$F_cell); TOL_REF <- 1e-8
  add("sample", "all respondents born in the country", TRUE, all(D0$birthplace == "native"), 0)
  add("sample", "weights: w is the fixed native-born weight (SPFWT0 / sum over eligible native-born respondents of the country)", TRUE, isTRUE(all(D0$w == D0$w_native)) && isTRUE(all(D0$w == D0$w_senate)) && all(tapply(D0$w, D0$iso3c, sum) <= 1 + 1e-9), 0)
} else {
  EXP <- data.frame(dom = c("NUM", "LIT", "APS"), b = c(-1.3785, -1.5288, -1.5710), se = c(1.8150, 1.9497, 1.5373)); EXP_N <- 23641L; EXP_F <- 24.3589; TOL_REF <- 6e-5
  add("sample", "weights: w is the fixed senate weight column; weights sum to at most 1 per country (normalised over the full eligible country sample)", TRUE, isTRUE(all(D0$w == D0$w_senate)) && all(tapply(D0$w_senate, D0$iso3c, sum) <= 1 + 1e-9), 0)
}
add("sample", "respondents", as.integer(EXP_N), nrow(D0), 0); add("sample", "cells (headline clusters)", 49L, ncl(D0), 0); add("sample", "countries", 12L, dplyr::n_distinct(D0$iso3c), 0)
add("sample", "ccell identical to cell", TRUE, identical(D0$ccell, D0$cell), 0)
# fresh, independent refit of the headline 2SLS (fixest IV with absorbed effects, cell clusters), pooled by Rubin's rules
fresh <- lapply(EXP$dom, function(dom) { bs <- vs <- numeric(NPV)
  for (k in 1:NPV) { d <- dd(D0, k); m <- feols(as.formula(sprintf("PV%s%d ~ %s | %s | ptr_level ~ ln_births", dom, k, CTL_H, FE_T)), d, weights = ~w, vcov = ~ccell); bs[k] <- coef(m)["fit_ptr_level"]; vs[k] <- se(m)["fit_ptr_level"]^2 }
  b <- mean(bs); se_p <- sqrt(mean(vs) + (1 + 1 / NPV) * var(bs)); c(b = b, se = se_p, lo = b - qt(.975, 48) * se_p, hi = b + qt(.975, 48) * se_p) }); names(fresh) <- EXP$dom
BASE <- list()
for (i in seq_len(nrow(EXP))) { dom <- EXP$dom[i]; r <- RES4[[dom]]; f <- fresh[[dom]]
  add("baseline", paste(dom, "2SLS: fresh refit vs expected reference", if (SAMPLE_ID == "native") "(independent corrected reference, full precision)" else "(4 decimals)"), EXP$b[i], unname(f["b"]), TOL_REF)
  add("baseline", paste(dom, "cell SE: fresh refit vs expected reference"), EXP$se[i], unname(f["se"]), TOL_REF)
  add("baseline", paste(dom, "2SLS: saved state vs fresh refit"), unname(f["b"]), r$iv$b, 1e-8); add("baseline", paste(dom, "cell SE: saved state vs fresh refit"), unname(f["se"]), r$iv$se_h, 1e-8)
  add("baseline", paste(dom, "Wald t(48) interval: saved state vs fresh refit"), unname(f[c("lo", "hi")]), unname(r$ci[c("lo", "hi")]), 1e-8); add("baseline", paste(dom, "reference df = 48"), 48, r$df, 0)
  BASE[[dom]] <- data.frame(domain = dom, beta = f["b"], se_cell = f["se"], wald_lo = f["lo"], wald_hi = f["hi"], row.names = NULL) }
add("baseline", sprintf("first-stage cell-clustered F (expected %.10g)", EXP_F), EXP_F, HEAD_FS$F_h, TOL_REF * max(1, EXP_F))
fs <- feols(as.formula(sprintf("ptr_level ~ ln_births + %s | %s", CTL_H, FE_T)), dd(D0, 1), weights = ~w, vcov = ~ccell); add("baseline", "first-stage F: fresh refit vs saved state", unname((coef(fs)["ln_births"] / se(fs)["ln_births"])^2), HEAD_FS$F_h, 1e-8)

# ---- 2. Cheap validation of the auxiliary regression and the conventional clustered variance --------------------------------------------------------------------------------------------------------
indep_t <- function(m, clvar, d) {     # independent weighted-LS cluster-robust t of ln births (QR, not normal equations): own sandwich, G/(G-1) x (N-1)/(N-K), K = all columns of the design matrix
  X <- model.matrix(m, type = "rhs"); stopifnot(nrow(X) == nrow(d)); f <- stats::lm.wfit(X, d$y, d$w); stopifnot(f$rank == ncol(X)); A <- chol2inv(f$qr$qr[seq_len(ncol(X)), seq_len(ncol(X)), drop = FALSE])
  S <- rowsum(X * (d$w * f$residuals), as.character(d[[clvar]])); G <- nrow(S); N <- nrow(X); K <- ncol(X); V <- (G / (G - 1)) * ((N - 1) / (N - K)) * A %*% crossprod(S) %*% A; j <- which(colnames(X) == "ln_births")
  c(b = unname(f$coefficients[j]), se = sqrt(V[j, j]), t = unname(f$coefficients[j]) / sqrt(V[j, j]), G = G, K = K) }
VAL1 <- list()
for (dom in WCB_SETTINGS$domains) for (k in WCB_SETTINGS$pairs) { d <- wcb_pair_data(D0, dom, k)
  m_fe <- feols(y ~ ln_births + female + pared_f + ln_gdp_b1 + edu_spend + unemp_rate | iso3c + iso3c[tr], d, weights = ~w, fixef.tol = 1e-10)       # the equivalent regression as in the 2SLS (absorbed effects)
  m_d <- feols(as.formula(paste("y ~", WCB_RHS)), d, weights = ~w)
  for (clu in names(WCB_SETTINGS$clusterings)) { cl <- WCB_SETTINGS$clusterings[[clu]]; it <- indep_t(m_d, cl$var, d)
    se_d <- unname(se(m_d, vcov = as.formula(paste("~", cl$var)))["ln_births"]); se_fe <- unname(se(m_fe, vcov = as.formula(paste("~", cl$var)))["ln_births"])
    VAL1[[length(VAL1) + 1]] <- data.frame(domain = dom, pair = k, clustering = clu, coef_fe = unname(coef(m_fe)["ln_births"]), coef_dummies = unname(coef(m_d)["ln_births"]), coef_indep = unname(it["b"]),
      se_indep = unname(it["se"]), se_dummies_fixest = se_d, se_fe_fixest = se_fe, K_dummies = unname(it["K"]), G = unname(it["G"]), N = nobs(m_d)) } }
VAL1 <- bind_rows(VAL1)
add("auxiliary_regression", "coefficient: absorbed-effects fit (| iso3c + iso3c[tr]) vs own QR weighted least squares on the explicit-dummy design, all 30 regressions (max abs diff)", 0, max(abs(VAL1$coef_fe - VAL1$coef_indep)), 1e-7, "absorbed fit run with fixef.tol = 1e-10")
add("auxiliary_regression", "coefficient: absorbed-effects fit vs fixest on the explicit-dummy design (max abs diff; fixest solves the uncentred-trend normal equations by Cholesky, hence ~1e-6)", 0, max(abs(VAL1$coef_fe - VAL1$coef_dummies)), 5e-6, "relative difference below 2e-7")
add("auxiliary_regression", "clustered SE: own sandwich (QR) vs fixest on the dummy design (max rel diff, both clusterings)", 0, max(abs(VAL1$se_indep / VAL1$se_dummies_fixest - 1)), 1e-6)
rc <- VAL1 %>% filter(clustering == "cell") %>% summarise(r = max(abs(se_dummies_fixest / se_fe_fixest - 1)))
add("finite_sample", "cell clustering: SE of the explicit-dummy design equals the headline fixest SE with absorbed effects (K counts every parameter in both)", 0, rc$r, 1e-6, "same K, same correction")
rr <- VAL1 %>% filter(clustering == "ctry") %>% summarise(lo = min(se_dummies_fixest / se_fe_fixest), hi = max(se_dummies_fixest / se_fe_fixest))
add("finite_sample", "country clustering: the ratio of the explicit-dummy SE to the headline-convention SE is one constant for all 30 regressions (fixest drops the country effects, nested in the country clusters, from K; the dummy design counts them)", 0, rr$hi - rr$lo, 1e-6,
    sprintf("constant ratio %.6f = sqrt((N-K_headline)/(N-K_dummies)); K_dummies = %d; a constant factor multiplies the observed t and every bootstrap t alike, so the bootstrap p-value is unchanged", rr$lo, unique(VAL1$K_dummies)))
for (dom in WCB_SETTINGS$domains) add("auxiliary_regression", paste(dom, "mean of the ten pair coefficients = pooled reduced form of the main file"), RES4[[dom]]$rf$b, mean(VAL1$coef_dummies[VAL1$domain == dom & VAL1$clustering == "cell"]), 5e-6, "the saved state used fixest default demeaning tolerance (1e-6)")

# ---- 3. The 60 bootstrap runs (cached) and draw-level validation -----------------------------------------------------------------------------------------------------------------------------------
KEY <- wcb_key(D0); cache_path <- file.path(CACHE, paste0("wcb_ar_", KEY, ".rds")); cat("input key:", KEY, "\n")
if (!RECOMPUTE && file.exists(cache_path)) { CACHED <- readRDS(cache_path); message("[wcb] reusing cached results (key ", KEY, ")") } else {
  if (RECOMPUTE) message("[wcb] --recompute: rerunning all bootstraps") else message("[wcb] no cache for this key: running all bootstraps")
  rows <- list(); TB <- list(); t0 <- Sys.time()
  for (dom in WCB_SETTINGS$domains) for (clu in names(WCB_SETTINGS$clusterings)) for (k in WCB_SETTINGS$pairs) { cfg <- WCB_SETTINGS$clusterings[[clu]]; d <- wcb_pair_data(D0, dom, k); o <- wcb_boot_one(d, clu); bt <- o$bt
    it <- indep_t(o$model, cfg$var, d); G <- unname(bt$N_G[1]); m_fe <- feols(y ~ ln_births + female + pared_f + ln_gdp_b1 + edu_spend + unemp_rate | iso3c + iso3c[tr], d, weights = ~w, vcov = as.formula(paste("~", cfg$var)))
    t_head <- unname(coef(m_fe)["ln_births"] / se(m_fe)["ln_births"])
    rows[[length(rows) + 1]] <- data.frame(sample = SAMPLE_ID, outcome = dom, clustering = clu, cluster_variable = cfg$var, bootstrap_weights = cfg$weights, pair = k, n_clusters = G, N = bt$N, B = length(bt$t_boot),
      seed = WCB_SETTINGS$seed, null = "beta0 = 0 (reduced-form test of the excluded instrument)", coef_ln_births = unname(bt$point_estimate), t_observed_package = unname(bt$t_stat), t_observed_indep = unname(it["t"]),
      t_conventional_headline_convention = t_head, p_conventional_t_G1 = 2 * pt(-abs(t_head), G - 1), p_bootstrap_conditional_on_pair = unname(bt$p_val), p_recomputed_from_draws = mean(abs(bt$t_stat) < abs(bt$t_boot)),
      min_abs_boot_t = min(abs(bt$t_boot)), max_abs_boot_t = max(abs(bt$t_boot)), input_key = KEY, stringsAsFactors = FALSE)
    TB[[paste(dom, clu, k)]] <- as.numeric(bt$t_boot) }
  RES <- bind_rows(rows); cat("bootstrap time:", format(round(difftime(Sys.time(), t0, units = "mins"), 1)), "\n")
  # draw-level validation: reconstruct the bootstrap weights (dqrng stream after dqset.seed) and re-estimate the full model with feols on the bootstrap outcome y* = restricted fit + v_g x restricted residual
  DRAW <- NULL
  if (DO_VALIDATE) { DRAW <- list(); nb <- 25
    for (dom in WCB_SETTINGS$domains) for (clu in names(WCB_SETTINGS$clusterings)) for (k in c(1, 10)) { cfg <- WCB_SETTINGS$clusterings[[clu]]; d <- wcb_pair_data(D0, dom, k); B <- WCB_SETTINGS$B
      mr <- feols(as.formula(paste("y ~", WCB_RHS_R)), d, weights = ~w); fit_r <- as.numeric(predict(mr)); res_r <- as.numeric(resid(mr)); lev <- sort(unique(as.character(d[[cfg$var]]))); G <- length(lev)
      dqrng::dqset.seed(WCB_SETTINGS$seed)
      v <- matrix(if (cfg$weights == "rademacher") dqrng::dqsample(c(-1L, 1L), G * (B + 1), replace = TRUE) else dqrng::dqsample(c(-sqrt((3:1) / 2), sqrt((1:3) / 2)), G * (B + 1), replace = TRUE), G, B + 1)
      gi <- match(as.character(d[[cfg$var]]), lev); tb <- TB[[paste(dom, clu, k)]]; dif <- numeric(nb)
      for (b in seq_len(nb)) { d$ys <- fit_r + v[gi, b + 1] * res_r; mb <- feols(as.formula(paste("ys ~", WCB_RHS)), d, weights = ~w, vcov = as.formula(paste("~", cfg$var))); dif[b] <- unname(coef(mb)["ln_births"] / se(mb)["ln_births"]) - tb[b] }
      DRAW[[length(DRAW) + 1]] <- data.frame(outcome = dom, clustering = clu, pair = k, draws_checked = nb, max_abs_diff = max(abs(dif))) }
    DRAW <- bind_rows(DRAW) }
  CACHED <- list(key = KEY, results = RES, t_boot = TB, draw_validation = DRAW, created = format(Sys.time(), "%Y-%m-%d %H:%M:%S")); saveRDS(CACHED, cache_path) }
RES <- CACHED$results; stopifnot(identical(CACHED$key, KEY), nrow(RES) == 60)
add("bootstrap", "60 runs: 3 outcomes x 2 clusterings x 10 pairs", 60L, nrow(RES), 0); add("bootstrap", "B = 9,999 draws in every run", TRUE, all(RES$B == 9999L), 0); add("bootstrap", "one seed, recorded", WCB_SETTINGS$seed, unique(RES$seed), 0)
add("bootstrap", "cluster counts: 49 cells, 12 countries", c(49L, 12L), c(unique(RES$n_clusters[RES$clustering == "cell"]), unique(RES$n_clusters[RES$clustering == "ctry"])), 0)
add("bootstrap", "package observed t = own cluster-robust t (max abs diff)", 0, max(abs(RES$t_observed_package - RES$t_observed_indep)), 1e-5)
add("bootstrap", "p-value recomputed from the saved draws = package p-value", 0, max(abs(RES$p_bootstrap_conditional_on_pair - RES$p_recomputed_from_draws)), 1e-12)
add("bootstrap", "bootstrap weights: Rademacher for cells, Webb for countries", TRUE, all(RES$bootstrap_weights[RES$clustering == "cell"] == "rademacher") && all(RES$bootstrap_weights[RES$clustering == "ctry"] == "webb"), 0)
if (!is.null(CACHED$draw_validation)) { dv <- CACHED$draw_validation
  add("bootstrap", sprintf("bootstrap draws: package t* = independent feols re-estimation under the reconstructed weights (%d cases x %d draws; max abs diff)", nrow(dv), dv$draws_checked[1]), 0, max(dv$max_abs_diff), 5e-4, "differences are numerical (package works in compiled single-pass algebra)") }
# reading rules for the report (restrictions of the brief): pair-specific p-values only; no pooling, averaging or stacking
add("restrictions", "no pooled p-value is computed in this script", TRUE, !any(grepl("pooled|combined|average", names(RES), ignore.case = TRUE)), 0)

# ---- 4. Write outputs --------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
write.csv(RES %>% select(-p_recomputed_from_draws), OUT_CSV, row.names = FALSE)
CK <- bind_rows(chk); write.csv(CK, file.path(OUT_DIR, "validation_checks.csv"), row.names = FALSE)
write.csv(bind_rows(BASE) %>% mutate(sample = SAMPLE_ID, F_cell = HEAD_FS$F_h, N = nrow(D0), cells = ncl(D0), countries = dplyr::n_distinct(D0$iso3c)), file.path(OUT_DIR, "baseline_verification.csv"), row.names = FALSE)
write.csv(VAL1, file.path(OUT_DIR, "auxiliary_regression_validation_detail.csv"), row.names = FALSE)
if (!is.null(CACHED$draw_validation)) write.csv(CACHED$draw_validation, file.path(OUT_DIR, "draw_level_validation.csv"), row.names = FALSE)
desc <- RES %>% group_by(outcome, clustering, n_clusters, bootstrap_weights) %>% summarise(pairs = n(), p_min = min(p_bootstrap_conditional_on_pair), p_median = median(p_bootstrap_conditional_on_pair), p_max = max(p_bootstrap_conditional_on_pair), .groups = "drop")
write.csv(desc, file.path(OUT_DIR, "descriptive_summary.csv"), row.names = FALSE)   # descriptive only: not a pooled p-value and not a pooled test
vers <- list(R = R.version.string, fwildclusterboot = as.character(packageVersion("fwildclusterboot")), summclust = as.character(packageVersion("summclust")), fixest = as.character(packageVersion("fixest")), dqrng = as.character(packageVersion("dqrng")))
st <- c(WCB_SETTINGS, list(version = WCB_VERSION, sample = SAMPLE_ID, input_key = KEY, packages = vers, created = CACHED$created, driver = "analysis/scripts/v6_33_wild_bootstrap_ar.R", auxiliary_regression = paste("y ~", WCB_RHS), restricted_model = paste("y ~", WCB_RHS_R)))
writeLines(jsonlite::toJSON(st, auto_unbox = TRUE, pretty = TRUE), file.path(OUT_DIR, "settings.json")); writeLines(capture.output(sessionInfo()), file.path(OUT_DIR, "session_info.txt"))
cat(sprintf("\nchecks: %d, passed: %d\n", nrow(CK), sum(CK$pass))); print(desc, width = 200)
if (!all(CK$pass)) { print(CK[!CK$pass, ]); stop("validation failed") }
cat("WILD BOOTSTRAP AR CHECK DONE; results in ", OUT_CSV, "\n")
