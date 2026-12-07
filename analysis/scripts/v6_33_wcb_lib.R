# v6_33_wcb_lib.R (17 Oct 2026): shared definitions of the conditional wild-cluster-bootstrap Anderson-Rubin check (appendix A15).
# Used by v6_33_wild_bootstrap_ar.R (computes and caches the results) and by thesis_appendix.Rmd (reads the saved CSV and refuses stale results). Estimates nothing by itself.
#
# WHAT IS TESTED. H0: the structural coefficient on the PTR is zero (beta0 = 0). Anderson-Rubin auxiliary regression: outcome Y - beta0 * PTR on the excluded instrument (ln births), the same controls, country
# fixed effects, country linear trends and weights as the 2SLS. With beta0 = 0 the outcome is Y itself, so the AR test of beta0 = 0 is the test of the excluded instrument in the REDUCED FORM. It gives no new
# coefficient and no bootstrap confidence interval. It is identical for the PTR in levels and for ln PTR (the treatment does not enter when beta0 = 0), so it is not repeated as evidence for the two functional forms.
# ONE REGRESSION PER PLAUSIBLE-VALUE / IMPUTATION PAIR k (plausible value k with the parental-education imputation k), as in the 2SLS and the pooled AR; the ten p-values are conditional on the pair and are never combined.
#
# IMPLEMENTATION. fwildclusterboot::boottest() (Fischer and Roodman; the fast algorithm of Roodman, MacKinnon, Nielsen and Webb 2019, "WCR": restricted/null-imposed wild cluster bootstrap-t, bootstrap_type "fnw11").
# Weights are supported only for models WITHOUT absorbed fixed effects (the package aborts for weights + `fe`), and varying-slope effects (`iso3c[tr]`) are not supported, so the country effects and the country linear trends are
# entered as explicit regressors, i(iso3c) + i(iso3c, tr): the same linear model as `| iso3c + iso3c[tr]`, estimated by WLS with the same weights. Coefficient identical, variance identical up to the finite-sample factor
# (the validation script documents it). The bootstrap p-value does not depend on that factor: it multiplies the observed and every bootstrap t by the same constant.

WCB_VERSION <- "v6.33-1"
WCB_SETTINGS <- list(
  B = 9999L, seed = 20261017L, hypothesis = "beta0 = 0 (AR auxiliary regression = reduced form of the outcome on ln births)", param = "ln_births",
  null_imposed = TRUE, statistic = "bootstrap-t (restricted, WCR)", bootstrap_type = "fnw11", p_val_type = "two-tailed", conf_int = FALSE, sampling = "dqrng", nthreads = 1L, engine = "R",
  finite_sample = "boot_ssc(adj = TRUE, fixef.K = 'none', cluster.adj = TRUE, cluster.df = 'conventional'): (N-1)/(N-K) x G/(G-1), K = all regressors incl. explicit country dummies and trends",
  p_value = "mean(|t_obs| < |t*|) over the B bootstrap draws (the package convention; the original sample is not one of the draws)",
  clusterings = list(cell = list(var = "ccell", weights = "rademacher", label = "country x age-band cell (main)"), ctry = list(var = "iso3c", weights = "webb", label = "country (sensitivity)")),
  domains = c("NUM", "LIT", "APS"), pairs = 1:10)
WCB_CTL <- "female + pared_f + ln_gdp_b1 + edu_spend + unemp_rate"      # = CTL_H of the main file (checked by the driver)
WCB_RHS <- paste("ln_births +", WCB_CTL, "+ i(iso3c) + i(iso3c, tr)")
WCB_RHS_R <- paste(WCB_CTL, "+ i(iso3c) + i(iso3c, tr)")                  # the restricted model of the null (no ln births)

# Hash of everything the results depend on: the data columns, the settings, the code version and the package versions. A change in any of them gives a new key, so stale results cannot be reused silently.
wcb_key <- function(D) {
  cols <- c(paste0("PV", WCB_SETTINGS$domains[1], 1:10), paste0("PV", WCB_SETTINGS$domains[2], 1:10), paste0("PV", WCB_SETTINGS$domains[3], 1:10), paste0("pared_imp", 1:10),
            "ln_births", "female", "ln_gdp_b1", "edu_spend", "unemp_rate", "w", "tr", "iso3c", "ccell")
  stopifnot(all(cols %in% names(D)))
  vers <- vapply(c("fwildclusterboot", "fixest", "dqrng"), function(p) as.character(utils::packageVersion(p)), "")
  digest::digest(list(WCB_VERSION, WCB_SETTINGS, WCB_RHS, WCB_RHS_R, vers, as.data.frame(D[, cols])), algo = "md5")
}

wcb_pair_data <- function(D, dom, k) { d <- dd(D, k); d$iso3c <- as.character(d$iso3c); d$y <- d[[paste0("PV", dom, k)]]; d }

wcb_muffle_seed_note <- function(expr) withCallingHandlers(expr, warning = function(w) if (grepl("seeding behavior", conditionMessage(w))) invokeRestart("muffleWarning"))

# One null-imposed wild cluster bootstrap-t of the excluded instrument for one pair and one clustering.
wcb_boot_one <- function(d, clu, B = WCB_SETTINGS$B, seed = WCB_SETTINGS$seed) {
  cfg <- WCB_SETTINGS$clusterings[[clu]]
  m <- fixest::feols(stats::as.formula(paste("y ~", WCB_RHS)), d, weights = ~w)
  set.seed(seed); dqrng::dqset.seed(seed)       # both seeds are needed for reproducibility (R's RNG and dqrng); set before every call
  bt <- wcb_muffle_seed_note(fwildclusterboot::boottest(m, param = WCB_SETTINGS$param, clustid = cfg$var, B = B, type = cfg$weights, impose_null = TRUE, p_val_type = WCB_SETTINGS$p_val_type,
          conf_int = FALSE, bootstrap_type = WCB_SETTINGS$bootstrap_type, sampling = WCB_SETTINGS$sampling, nthreads = WCB_SETTINGS$nthreads, engine = WCB_SETTINGS$engine,
          ssc = fwildclusterboot::boot_ssc(adj = TRUE, fixef.K = "none", cluster.adj = TRUE, cluster.df = "conventional")))
  list(model = m, bt = bt)
}
