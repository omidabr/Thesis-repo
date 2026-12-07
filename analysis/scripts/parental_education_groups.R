# Author-requested separate 2SLS regressions for all three parental-education groups.
# Historical state and microdata are read only. Only aggregate outputs are written.
.libPaths(c(file.path(Sys.getenv("LOCALAPPDATA"), "R/win-library/4.6"), .libPaths()))
suppressPackageStartupMessages({library(dplyr); library(tidyr); library(fixest)})
P3_ROOT <- Sys.getenv("THESIS_REPO", "C:/uni/PADOVA/Thesis/thesis-repo")
P3_OUT <- file.path(P3_ROOT, "outputs/parental_education_groups")
dir.create(P3_OUT, recursive = TRUE, showWarnings = FALSE)
load(file.path(Sys.getenv("PIAAC_DIR", "C:/uni/PADOVA/Thesis/PIAAC"), "cache/v6_main_state.RData"))
TREAT <- "ptr_level"; CL_HEAD <- "cell"
setFixest_nthreads(2)
source(file.path(P3_ROOT, "analysis/scripts/v6_19_pared_lib.R"))
P3_CTL <- "female + ln_gdp_b1 + edu_spend + unemp_rate"
P3_LABELS <- c("Below upper secondary", "Upper secondary or post-secondary non-tertiary", "Tertiary")
stopifnot(SAMPLE_ID == "native", nrow(D0) == 19063, NPV == 10,
          n_distinct(D0$ccell) == 49, TRT() == "ptr_level")
p3_pairs <- lapply(seq_len(NPV), function(k) {
  dat <- dd(D0, k); dat$p3_group <- dat[[paste0("pared_imp", k)]]
  stopifnot(all(dat$p3_group %in% 1:3)); dat
})
p3_results <- p3_validation <- p3_pair_results <- p3_membership <- list()
for (g in 1:3) {
  dats <- lapply(p3_pairs, function(dat) { d <- dat[dat$p3_group == g, ]; d$L <- g; d })
  cells_k <- vapply(dats, function(d) n_distinct(d$ccell), integer(1))
  stopifnot(all(cells_k == 49L), all(vapply(dats, function(d) n_distinct(d$iso3c), integer(1)) == 12L))
  fs <- fs_row(dats[[1]], ctl = P3_CTL)
  df <- min(cells_k) - 1L
  # Group membership follows imputation k paired with plausible value k.
  # Weights keep the native-eligible country denominator; no group renormalization.
  for (k in seq_len(NPV)) p3_membership[[length(p3_membership) + 1L]] <- data.frame(
    group = g, imputation = k, respondents = nrow(dats[[k]]), cells = cells_k[k],
    retained_weight = sum(dats[[k]]$w), smallest_cell = min(table(dats[[k]]$ccell)))
  ingredients <- lapply(seq_len(NPV), function(k) v619_ar_parts(dats[[k]], FE_T, P3_CTL,
      "ln_births", "ptr_level", paste0("PV", c("NUM", "LIT", "APS"), k), "cell"))
  for (dm in c("NUM", "LIT", "APS")) {
    bk <- vk <- vck <- rfk <- rfvar <- numeric(NPV)
    for (k in seq_len(NPV)) {
      dat <- dats[[k]]
      fm <- as.formula(sprintf("PV%s%d ~ %s | %s | ptr_level ~ ln_births", dm, k, P3_CTL, FE_T))
      model <- feols(fm, dat, weights = ~w, vcov = ~ccell, notes = FALSE)
      stopifnot(nobs(model) == nrow(dat))
      bk[k] <- coef(model)[["fit_ptr_level"]]
      vk[k] <- vcov(model)["fit_ptr_level", "fit_ptr_level"]
      vck[k] <- se(model, vcov = ~iso3c)[["fit_ptr_level"]]^2
      pt <- ingredients[[k]]$parts[[paste0("PV", dm, k)]]
      stopifnot(abs(pt$cy / pt$cx - bk[k]) < 1e-6 * max(1, abs(bk[k])))
      rfk[k] <- pt$cy; rfvar[k] <- pt$Vyy[1, 1]
      p3_pair_results[[length(p3_pair_results) + 1L]] <- data.frame(group = g, domain = dm,
        pair = k, respondents = nrow(dat), coefficient = bk[k], variance_cell = vk[k],
        variance_country = vck[k], reduced_form = pt$cy, first_stage = pt$cx)
    }
    b <- mean(bk); se_b <- sqrt(mean(vk) + (1 + 1 / NPV) * var(bk))
    se_c <- sqrt(mean(vck) + (1 + 1 / NPV) * var(bk))
    pts <- lapply(seq_len(NPV), function(k) ingredients[[k]]$parts[[paste0("PV", dm, k)]])
    cy <- vapply(pts, `[[`, numeric(1), "cy"); cx <- vapply(pts, `[[`, numeric(1), "cx")
    vyy <- mean(vapply(pts, function(z) z$Vyy[1, 1], numeric(1))) + (1 + 1 / NPV) * var(cy)
    vxy <- mean(vapply(pts, function(z) z$Vxy[1, 1], numeric(1))) + 2 * (1 + 1 / NPV) * cov(cy, cx)
    vxx <- mean(vapply(pts, function(z) z$Vxx[1, 1], numeric(1))) + (1 + 1 / NPV) * var(cx)
    grid <- ar_grid()
    P <- list(cb = mean(cy) - grid * mean(cx), vb = vyy - grid * vxy + grid^2 * vxx,
              grid = grid, G = min(cells_k), cl = "cell")
    A <- ar_set(P); E <- ar_exact(P); V <- ar_grid_vs_exact(P)
    stopifnot(E$quad_dev < 1e-10, V$agree, all(is.finite(P$vb)), all(P$vb > 0),
              any(b >= E$components$lo & b <= E$components$hi))
    # Independent endpoint check using direct fixest null regressions.
    ends <- unique(as.numeric(unlist(E$components)))
    ends <- ends[is.finite(ends)]
    endpoint_error <- if (!length(ends)) 0 else max(vapply(ends, function(b0) {
      coeff <- vari <- numeric(NPV)
      for (k in seq_len(NPV)) {
        dat <- dats[[k]]; dat$p3_net <- dat[[paste0("PV", dm, k)]] - b0 * dat$ptr_level
        m <- feols(as.formula(sprintf("p3_net ~ ln_births + %s | %s", P3_CTL, FE_T)),
                   dat, weights = ~w, vcov = ~ccell, notes = FALSE)
        coeff[k] <- coef(m)[["ln_births"]]; vari[k] <- vcov(m)["ln_births", "ln_births"]
      }
      abs(abs(mean(coeff)) / sqrt(mean(vari) + (1 + 1 / NPV) * var(coeff)) - qt(.975, df))
    }, numeric(1)))
    stopifnot(endpoint_error < 1e-6)
    p3_results[[length(p3_results) + 1L]] <- data.frame(group = g, parental_education = P3_LABELS[g],
      domain = dm, coefficient = b, se_cell = se_b, wald_lo = b - qt(.975, df) * se_b,
      wald_hi = b + qt(.975, df) * se_b, p_cell = 2 * pt(-abs(b / se_b), df),
      ar_set = fmt_ar(A), ar_lo = min(E$components$lo), ar_hi = max(E$components$hi),
      ar_bounded = E$bounded, ar_zero = ar_contains_zero(A), se_country = se_c,
      first_stage = fs$pi, first_stage_se = fs$se_cell, first_stage_F = fs$F_cell,
      first_stage_F_country = fs$F_ctry, respondents_imp1 = nrow(dats[[1]]),
      respondents_min = min(vapply(dats, nrow, integer(1))), respondents_max = max(vapply(dats, nrow, integer(1))),
      cells = min(cells_k), countries = 12L, df = df, reduced_form = mean(rfk),
      reduced_form_se = sqrt(mean(rfvar) + (1 + 1 / NPV) * var(rfk)))
    p3_validation[[length(p3_validation) + 1L]] <- data.frame(group = g, domain = dm,
      quadratic_error = E$quad_dev, grid_exact_difference = V$max_abs_diff,
      direct_endpoint_t_error = endpoint_error)
  }
  cat("Completed group", g, P3_LABELS[g], ": N", nrow(dats[[1]]), "F", round(fs$F_cell, 2), "\n")
}
res <- bind_rows(p3_results)
# The first group is identical to the existing lower-parental-education regression.
stopifnot(max(abs(res$coefficient[res$group == 1] - c(-3.842, -2.567, -1.479))) < .0006)
if (!is.null(V619$A) && all(c("L", "domain", "b", "se") %in% names(V619$A))) {
  old <- V619$A[V619$A$L == 1, ]
  for (dm in c("NUM", "LIT", "APS")) stopifnot(
    abs(res$coefficient[res$group == 1 & res$domain == dm] - old$b[old$domain == dm]) < 1e-7,
    abs(res$se_cell[res$group == 1 & res$domain == dm] - old$se[old$domain == dm]) < 1e-7)
}
write.csv(res, file.path(P3_OUT, "three_group_regressions.csv"), row.names = FALSE)
write.csv(bind_rows(p3_pair_results), file.path(P3_OUT, "paired_estimates.csv"), row.names = FALSE)
write.csv(bind_rows(p3_validation), file.path(P3_OUT, "ar_validation.csv"), row.names = FALSE)
write.csv(bind_rows(p3_membership), file.path(P3_OUT, "group_membership_summary.csv"), row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(P3_OUT, "session_info.txt"))
print(res %>% select(parental_education, domain, coefficient, se_cell, wald_lo, wald_hi,
                     ar_set, first_stage_F, respondents_imp1))
