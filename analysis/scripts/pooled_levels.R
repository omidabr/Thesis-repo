# Re-estimate the existing full-resident pooled-cycle design with PTR in levels.
# Inputs and historical caches are read only; all new outputs are aggregate CSVs here.
.libPaths(c(file.path(Sys.getenv("LOCALAPPDATA"), "R/win-library/4.6"), .libPaths()))
suppressPackageStartupMessages({library(dplyr); library(tidyr); library(fixest)})
POOL_ROOT <- Sys.getenv("THESIS_REPO", "C:/uni/PADOVA/Thesis/thesis-repo")
POOL_OUT <- file.path(POOL_ROOT, "outputs/pooled_levels")
load(file.path(Sys.getenv("PIAAC_DIR", "C:/uni/PADOVA/Thesis/PIAAC"), "cache/v6_main_state.RData"))
setFixest_nthreads(2)
c1 <- read.csv(file.path(DATA_ROOT, "data/v6_c1_cells.csv")) %>% filter(in_sample)
lv1 <- read.csv(file.path(POOL_OUT, "cycle1_ptr_levels.csv"))
c1 <- c1 %>% left_join(lv1 %>% select(iso3c, band, ptr_level), c("iso3c", "band"))
r1 <- readRDS(file.path(DATA_ROOT, "cache/v6_c1_respondents.rds"))
d1 <- r1 %>% select(-cell) %>% inner_join(c1 %>% select(iso3c, band, cell, tr = mid_birth_year,
  ln_ptr, ptr_level, ln_births, ln_gdp_b1, edu_spend, unemp_rate), c("iso3c", "band"))
d1$w <- d1$w_senate
d1$tr2 <- (d1$tr - 1985)^2 / 100
dp <- bind_rows(D_FULL %>% mutate(cyc = 2L), d1 %>% mutate(cyc = 1L))
dp$ctry <- dp$iso3c
dp$iso3c <- paste(dp$ctry, dp$cyc)
dp$ccell <- paste(dp$cell, dp$cyc)
stopifnot(nrow(dp) == 46476, nrow(d1) == 22835, n_distinct(dp$ctry) == 16,
          n_distinct(dp$ccell) == 90, !anyNA(dp$ptr_level), all(dp$w > 0))
pool_model <- function(dom, treatment, iv = TRUE) {
  bk <- vk <- numeric(NPV)
  for (k in seq_len(NPV)) {
    dat <- dd(dp, k)
    form <- if (iv) sprintf("PV%s%d ~ %s | %s | %s ~ ln_births", dom, k, CTL_H, FE_T, treatment) else
      sprintf("PV%s%d ~ ln_births + %s | %s", dom, k, CTL_H, FE_T)
    model <- feols(as.formula(form), dat, weights = ~w, vcov = ~ctry, notes = FALSE)
    key <- if (iv) paste0("fit_", treatment) else "ln_births"
    bk[k] <- coef(model)[[key]]; vk[k] <- vcov(model)[key, key]
    stopifnot(nobs(model) == nrow(dp))
  }
  list(b = mean(bk), se = sqrt(mean(vk) + (1 + 1 / NPV) * var(bk)),
       pairs = data.frame(pair = seq_len(NPV), estimate = bk, variance = vk))
}
old_num <- pool_model("NUM", "ln_ptr")
old_fs <- feols(as.formula(sprintf("ln_ptr ~ ln_births + %s | %s", CTL_H, FE_T)),
                dd(dp, 1), weights = ~w, vcov = ~ctry, notes = FALSE)
stopifnot(abs(old_num$b - (-2.638419)) < 1e-5, abs(old_num$se - 15.454072) < 1e-5,
          abs(coef(old_fs)[["ln_births"]] - .541220) < 1e-5)
cat("Historical pooled log-PTR coefficient, SE and first stage reproduced.\n")
TREAT <- "ptr_level"
CL_HEAD <- "ctry"
fs <- feols(as.formula(sprintf("ptr_level ~ ln_births + %s | %s", CTL_H, FE_T)),
            dd(dp, 1), weights = ~w, vcov = ~ctry, notes = FALSE)
fs_b <- coef(fs)[["ln_births"]]; fs_se <- se(fs)[["ln_births"]]
df <- n_distinct(dp$ctry) - 1L
rows <- list(); verification <- list()
for (dm in c("NUM", "LIT")) {
  fit <- pool_model(dm, "ptr_level")
  rf <- pool_model(dm, "ptr_level", iv = FALSE)
  P <- ar_pool_raw(dp, dm, CTL_H, FE_T, cl = "ctry", ccol = "ctry")
  P$grid <- ar_grid()
  A <- ar_set(P)
  E <- ar_exact(P)
  V <- ar_grid_vs_exact(P)
  stopifnot(P$G == 16, E$quad_dev < 1e-10, V$agree,
            nrow(E$components) == 1, E$bounded,
            fit$b >= E$components$lo, fit$b <= E$components$hi)
  # Check exact endpoints with direct fixest null regressions, independently of the AR engine.
  at <- function(b0) {
    bk <- vk <- numeric(NPV)
    for (k in seq_len(NPV)) {
      dat <- dd(dp, k); dat$net_score <- dat[[paste0("PV", dm, k)]] - b0 * dat$ptr_level
      m <- feols(as.formula(sprintf("net_score ~ ln_births + %s | %s", CTL_H, FE_T)),
                 dat, weights = ~w, vcov = ~ctry, notes = FALSE)
      bk[k] <- coef(m)[["ln_births"]]; vk[k] <- vcov(m)["ln_births", "ln_births"]
    }
    abs(mean(bk)) / sqrt(mean(vk) + (1 + 1 / NPV) * var(bk))
  }
  endpoint_t <- vapply(c(E$components$lo, E$components$hi), at, numeric(1))
  stopifnot(max(abs(endpoint_t - qt(.975, df))) < 1e-6)
  rows[[dm]] <- data.frame(domain = dm, coefficient = fit$b, se_country = fit$se,
    wald_lo = fit$b - qt(.975, df) * fit$se, wald_hi = fit$b + qt(.975, df) * fit$se,
    ar_lo = E$components$lo, ar_hi = E$components$hi,
    reduced_form = rf$b, reduced_form_se = rf$se,
    first_stage = fs_b, first_stage_se = fs_se, first_stage_F = (fs_b / fs_se)^2,
    countries = 16L, country_cycle_cells = 90L, respondents = nrow(dp), df = df)
  verification[[dm]] <- data.frame(domain = dm, quadratic_fit_error = E$quad_dev,
    grid_exact_max_difference = V$max_abs_diff, lower_endpoint_t = endpoint_t[1],
    upper_endpoint_t = endpoint_t[2], critical_t = qt(.975, df))
  write.csv(fit$pairs, file.path(POOL_OUT, paste0("pooled_levels_pairs_", dm, ".csv")), row.names = FALSE)
}
result <- bind_rows(rows)
write.csv(result, file.path(POOL_OUT, "pooled_levels_results.csv"), row.names = FALSE)
write.csv(bind_rows(verification), file.path(POOL_OUT, "pooled_levels_ar_verification.csv"), row.names = FALSE)
write.csv(dp %>% group_by(ctry, cyc) %>% summarise(respondents = n(),
  cells = n_distinct(cell), retained_weight = sum(w), .groups = "drop"),
  file.path(POOL_OUT, "pooled_sample_by_country_cycle.csv"), row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(POOL_OUT, "session_info.txt"))
print(result)
