# v6_19_pared_lib.R: functions for the v6.19 parental-education checks (specification note, "v6.19 amendment"). Functions only: nothing runs when this file is sourced.
# Needs in the calling environment: the main-file helpers (mk_data, dd, fs_row, pool_fit, ar_parts, ar_set, fmt_ar, sd_pv, tw_t, tw_fit, tw_M, tw_rep, NPV, FE_T, VC), the data (D0, HC, RESP, P) and DOMS, L10.
# Used by scripts/v6_19_pared_checks.R (estimation, logs, results note), by thesis_main.Rmd (Section 5.5, Table 7) and by thesis_appendix.Rmd (appendix A11).
# v6.30: the endogenous regressor is the treatment of the main file, read through TRT() ("ptr_level", PTR in levels, headline; "ln_ptr", the previous log specification; if TRT() is not defined the old log behaviour applies). The Anderson-Rubin set is optional (ar = FALSE: Wald interval only).
# Same setup as scripts/v6_18_native_pared.R (L, imputation k paired with plausible value k, FE cell + iso3c^L + iso3c^L[tr], controls female + parental education + L x macro, instrument ln births x L, senate weights).
# Clustering: v6.32 (17 Oct 2026) the headline clustering CL_HEAD = "cell" (country x age-band cell, cluster column `ccell`, t(cells - 1) with the cells of the sample used); v6.27 to v6.31 it was "ctry" (t(11)). cl = "ctry" gives the country-clustered comparison. The wild cluster bootstrap is not in this file: the only bootstrap of the thesis is the conditional Anderson-Rubin check of appendix A15 (v6_33_wild_bootstrap_ar.R).

V619_CTL_B   <- "female + pared_f + L:ln_gdp_b1 + L:edu_spend + L:unemp_rate"      # within-cell controls
V619_CTL_MAC <- "L:ln_gdp_b1 + L:edu_spend + L:unemp_rate"                         # macro x L only (balance tests: the individual controls are the outcomes)
V619_FE_B    <- "cell + iso3c^L + iso3c^L[tr]"                                     # within-cell fixed effects
V619_FE_NT   <- "cell + iso3c^L"                                                   # R2: without the L-specific country trend
V619_CTL_G   <- "female + ln_gdp_b1 + edu_spend + unemp_rate"                      # part (A): separate groups, no parental-education dummies
v619_stars_p <- function(p) ifelse(p < 0.01, "***", ifelse(p < 0.05, "**", ifelse(p < 0.1, "*", "")))                      # stars from the p-value of the same row (t(clusters - 1) of that sample); no default reference distribution
v619_stars <- function(b, se, df) v619_stars_p(wald_p(b, se, df))
v619_rubin <- function(b, v) c(b = mean(b), se = sqrt(mean(v) + (1 + 1 / NPV) * var(b)))
V619_GRIDS <- list(seq(-300, 300, by = 1), seq(-1000, 1000, by = 2), seq(-5000, 5000, by = 10), seq(-30000, 30000, by = 50))                      # log PTR (unchanged)
V619_GRIDS_LV <- lapply(list(seq(-5, 5, by = 0.001), seq(-20, 20, by = 0.005), seq(-100, 100, by = 0.02), seq(-500, 500, by = 0.1), seq(-5000, 5000, by = 1), seq(-30000, 30000, by = 10)), round, 6)   # PTR in levels: the grid is widened while the set touches its edge
v619_trt <- function() if (exists("TRT", mode = "function")) TRT() else "ln_ptr"

# ---- data ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
v619_DK <- function(D) lapply(1:NPV, function(k) { d <- dd(D, k); d$L <- as.numeric(d[[paste0("pared_imp", k)]] == 1); d$lnb_L <- d$ln_births * d$L; d$lnp_L <- d[[v619_trt()]] * d$L; d })
v619_native <- function() readRDS(file.path(P, "step7_respondents.rds")) %>% dplyr::mutate(rowid = dplyr::row_number()) %>% dplyr::transmute(rowid, native = ifelse(A2_Q03A %in% 1:2, as.numeric(A2_Q03A == 1), NA_real_))
v619_native_sample <- function(D) {       # v6.18 native-born sample and weights: SPFWT0 / sum of SPFWT0 over all eligible native-born respondents of the country (the v6.34 headline weight)
  # v6.34: safe on data already restricted to the native-born and on data that already carry birthplace columns. The fixed weights come from the central helper (V634$native$w_native, analysis/scripts/v6_34_sample.R)
  # when it exists, otherwise they are recomputed from the full eligible cache exactly as in v6.18 (identical denominators: all eligible native-born records of the country, all age bands). No column is duplicated.
  if (exists("V634", envir = globalenv())) { NR <- get("V634", envir = globalenv())$native; DN <- D[D$rowid %in% NR$rowid, , drop = FALSE]; DN$w <- NR$w_native[match(DN$rowid, NR$rowid)]; return(DN) }
  NAT <- v619_native(); src <- RESP; if (!"native" %in% names(src)) src <- src %>% dplyr::left_join(NAT, "rowid")
  natall <- src %>% dplyr::filter(native %in% 1) %>% dplyr::group_by(iso3c) %>% dplyr::summarise(den = sum(SPFWT0), .groups = "drop")
  DN <- D; if (!"native" %in% names(DN)) DN <- DN %>% dplyr::left_join(NAT, "rowid")
  DN <- DN %>% dplyr::filter(native %in% 1) %>% dplyr::left_join(natall, "iso3c"); DN$w <- DN$SPFWT0 / DN$den; DN$den <- NULL; DN }

# ---- engine: Frisch-Waugh partialling, Rubin-pooled Anderson-Rubin set (as scripts/v6_18_native_pared.R) ----------------------------------------------------------------------------------
v619_partial <- function(d, fe, M) {
  colnames(M) <- paste0("v", seq_len(ncol(M))); dat <- cbind(as.data.frame(M), d[, c("iso3c", "tr", "cell", "band", "w", "L")])
  m <- suppressWarnings(feols(as.formula(sprintf("c(%s) ~ 1 | %s", paste(colnames(M), collapse = ", "), fe)), dat, weights = ~w))
  R <- if (ncol(M) == 1) matrix(as.numeric(resid(m)), ncol = 1) else sapply(m, function(z) as.numeric(resid(z))); stopifnot(nrow(R) == nrow(d)); R }
v619_eng <- function(d, fe, ctl, z, M_extra, cl = CL_HEAD) {        # engine for the regressor z + controls; M_extra: extra columns to partial on the fixed effects (outcomes, endogenous regressor)
  Xr <- model.matrix(as.formula(paste("~", z, "+", ctl)), d)[, -1, drop = FALSE]; stopifnot(colnames(Xr)[1] == z)
  R <- v619_partial(d, fe, cbind(Xr, M_extra)); nx <- ncol(Xr); Xt <- R[, 1:nx, drop = FALSE]; colnames(Xt) <- colnames(Xr); w <- d$w
  q <- qr(sqrt(w) * Xt, tol = 1e-9); keep <- sort(q$pivot[seq_len(q$rank)]); stopifnot(1 %in% keep); Xt <- Xt[, keep, drop = FALSE]
  G <- if (cl == "tw") min(n_distinct(d$iso3c), n_distinct(d$band)) else if (cl == "cell") n_distinct(d$ccell) else n_distinct(d$iso3c)
  list(eng = list(Xt = Xt, w = w, A = solve(crossprod(Xt, w * Xt)), K = ncol(Xt), cl = cl, g = list(C = if (cl == "cell") match(d$ccell, unique(d$ccell)) else match(d$iso3c, unique(d$iso3c)), B = match(d$band, unique(d$band)), X = match(d$cell, unique(d$cell)))), Rx = R[, -(1:nx), drop = FALSE], G = G) }
v619_vc <- function(cl) if (cl == "tw") ~iso3c + band else if (cl == "cell") ~ccell else ~iso3c
v619_kfac <- function(eng, fy, y, d, z, ctl, fe, cl) {          # small-sample factor calibrated on fixest's own SE of the reduced form
  se_fx <- unname(se(suppressWarnings(feols(as.formula(sprintf("%s ~ %s + %s | %s", y, z, ctl, fe)), d, weights = ~w, vcov = v619_vc(cl))))[z])
  se_fx^2 / tw_rep(eng$A %*% tw_M(eng, fy$S, fy$S) %*% eng$A) }
v619_ar_parts <- function(d, fe, ctl, z, x, ys, cl = CL_HEAD) {    # one imputation: ingredients of the AR set for each outcome in ys
  E <- v619_eng(d, fe, ctl, z, cbind(d[[x]], as.matrix(d[, ys, drop = FALSE])), cl); eng <- E$eng; fx <- tw_fit(eng, E$Rx[, 1])
  res <- lapply(seq_along(ys), function(j) { fy <- tw_fit(eng, E$Rx[, 1 + j]); k <- v619_kfac(eng, fy, ys[j], d, z, ctl, fe, cl)
    Vf <- function(a, b) k * eng$A %*% tw_M(eng, a, b) %*% eng$A; Vxy <- Vf(fy$S, fx$S); list(cy = fy$cf[1], cx = fx$cf[1], Vyy = Vf(fy$S, fy$S), Vxy = Vxy + t(Vxy), Vxx = Vf(fx$S, fx$S)) })
  names(res) <- ys; list(parts = res, G = E$G, K = eng$K) }
v619_grid_eval <- function(pt, grid) list(cb = pt$cy - grid * pt$cx, vb = vapply(grid, function(b) tw_rep(pt$Vyy - b * pt$Vxy + b^2 * pt$Vxx), numeric(1)))
v619_ar_rubin <- function(pts, G) {     # Rubin-pooled AR set over the plausible values; widen the grid while the set touches its edge
  for (gr in if (v619_trt() == "ptr_level") V619_GRIDS_LV else V619_GRIDS) { E <- lapply(pts, v619_grid_eval, grid = gr); CB <- sapply(E, `[[`, "cb"); VB <- sapply(E, `[[`, "vb")
    Pp <- list(cb = rowMeans(CB), vb = rowMeans(VB) + (1 + 1 / NPV) * apply(CB, 1, var), grid = gr, G = G); a <- ar_set(Pp); if (a["bounded"] == 1) break }
  a }

# ---- the within-cell difference (and any 2SLS with one endogenous x and one instrument z, FE/controls as given) -------------------------------------------------------------------------------
# DK: list over imputations k of data (plausible value k paired with imputation k). Returns one row per domain: first stage (imputation 1), 2SLS, SE, t(G-1) p, AR set.
v619_diff <- function(DK, fe = V619_FE_B, ctl = V619_CTL_B, z = "lnb_L", x = "lnp_L", doms = names(DOMS), cl = CL_HEAD, ar = TRUE) {
  vc <- v619_vc(cl); fs <- suppressWarnings(feols(as.formula(sprintf("%s ~ %s + %s | %s", x, z, ctl, fe)), DK[[1]], weights = ~w, vcov = vc)); pi <- unname(coef(fs)[z]); se_pi <- unname(se(fs)[z])
  pk <- if (ar) lapply(1:NPV, function(k) v619_ar_parts(DK[[k]], fe, ctl, z, x, paste0("PV", doms, k), cl)) else NULL; G <- if (ar) min(sapply(pk, `[[`, "G")) else if (cl == "tw") min(n_distinct(DK[[1]]$iso3c), n_distinct(DK[[1]]$band)) else ncl(DK[[1]], cl)   # G: clusters of the sample used (t(G - 1) reference)
  out <- dplyr::bind_rows(lapply(doms, function(dm) {
    est <- sapply(1:NPV, function(k) { m <- suppressWarnings(feols(as.formula(sprintf("PV%s%d ~ %s | %s | %s ~ %s", dm, k, ctl, fe, x, z)), DK[[k]], weights = ~w, vcov = vc)); c(coef(m)[paste0("fit_", x)], se(m)[paste0("fit_", x)]^2) })
    iv <- v619_rubin(est[1, ], est[2, ]); a <- c(lo = NA_real_, hi = NA_real_, bounded = NA_real_)
    if (ar) { chk <- sapply(1:NPV, function(k) with(pk[[k]]$parts[[paste0("PV", dm, k)]], cy / cx)); stopifnot(max(abs(chk - est[1, ])) < 1e-6 * max(1, abs(est[1, ]))); a <- v619_ar_rubin(lapply(1:NPV, function(k) pk[[k]]$parts[[paste0("PV", dm, k)]]), G) }
    data.frame(domain = dm, N = nrow(DK[[1]]), cells = n_distinct(DK[[1]]$cell), countries = n_distinct(DK[[1]]$iso3c), pi = pi, se_pi = se_pi, F = (pi / se_pi)^2, diff = unname(iv["b"]), se = unname(iv["se"]), G = G,
               p_t = unname(wald_p(iv["b"], iv["se"], G - 1)), ci_lo = unname(wald_ci(unname(iv["b"]), unname(iv["se"]), G - 1)["lo"]), ci_hi = unname(wald_ci(unname(iv["b"]), unname(iv["se"]), G - 1)["hi"]),
               ar_lo = unname(a["lo"]), ar_hi = unname(a["hi"]), ar_bounded = unname(a["bounded"]), AR = if (ar) fmt_ar(a) else NA_character_) }))
  out }

# ---- part (A): separate 2SLS by group -------------------------------------------------------------------------------------------------------------------------------------------------------
v619_levels <- function(DK, doms = names(DOMS), ar = TRUE) {
  out <- list(); tr <- v619_trt()
  for (g in c(1, 0)) {
    Dg <- lapply(DK, function(d) d[d$L == g, ]); d1 <- Dg[[1]]
    f1m <- suppressWarnings(feols(as.formula(sprintf("%s ~ ln_births + %s | %s", tr, V619_CTL_G, FE_T)), d1, weights = ~w, vcov = VC[[CL_HEAD]])); pi <- unname(coef(f1m)["ln_births"]); se_pi <- unname(se(f1m)["ln_births"])
    for (dm in doms) {
      est <- sapply(1:NPV, function(k) { m <- suppressWarnings(feols(as.formula(sprintf("PV%s%d ~ %s | %s | %s ~ ln_births", dm, k, V619_CTL_G, FE_T, tr)), Dg[[k]], weights = ~w, vcov = VC[[CL_HEAD]])); c(coef(m)[paste0("fit_", tr)], se(m)[paste0("fit_", tr)]^2) })
      iv <- v619_rubin(est[1, ], est[2, ]); Gm <- ncl(d1); ar_set_g <- c(lo = NA_real_, hi = NA_real_, bounded = NA_real_)
      if (ar) { pk <- lapply(1:NPV, function(k) v619_ar_parts(Dg[[k]], FE_T, V619_CTL_G, "ln_births", tr, paste0("PV", dm, k), CL_HEAD)); Gm <- min(sapply(pk, `[[`, "G")); ar_set_g <- v619_ar_rubin(lapply(1:NPV, function(k) pk[[k]]$parts[[1]]), Gm) }
      out[[length(out) + 1]] <- data.frame(L = g, domain = dm, N = nrow(d1), cells = n_distinct(d1$cell), countries = n_distinct(d1$iso3c), pi = pi, se_pi = se_pi, F = (pi / se_pi)^2, b = unname(iv["b"]), se = unname(iv["se"]), p_t = unname(wald_p(iv["b"], iv["se"], Gm - 1)),
                                           ci_lo = unname(wald_ci(unname(iv["b"]), unname(iv["se"]), Gm - 1)["lo"]), ci_hi = unname(wald_ci(unname(iv["b"]), unname(iv["se"]), Gm - 1)["hi"]), AR = if (ar) fmt_ar(ar_set_g) else NA_character_, ar_lo = unname(ar_set_g["lo"]), ar_hi = unname(ar_set_g["hi"]), ar_bounded = unname(ar_set_g["bounded"]))
    } }
  dplyr::bind_rows(out) }

# ---- V: falsification, placebo cohorts and balance, by group ----------------------------------------------------------------------------------------------------------------------------------------
# Coefficient on (outcome regressor x L) in an OLS with the within-cell fixed effects; imputation 1 for L and the parental-education dummies; outcome mean of the ten plausible values for the score; SE clustered by the headline clustering (CL_HEAD, the cell), p from t(clusters - 1) of the sample.
v619_ols <- function(d, y, rhs, ctl, fe = V619_FE_B) { m <- suppressWarnings(feols(as.formula(sprintf("%s ~ %s + %s | %s", y, rhs, ctl, fe)), d, weights = ~w, vcov = VC[[CL_HEAD]]))
  b <- unname(coef(m)[rhs]); s <- unname(se(m)[rhs]); data.frame(b = b, se = s, p = unname(wald_p(b, s, ncl(d) - 1)), N = nobs(m), cells = n_distinct(d$cell), countries = n_distinct(d$iso3c)) }
v619_validity <- function(DK) {
  d <- DK[[1]]; d$pvnum <- rowMeans(d[, paste0("PVNUM", 1:NPV)]); if (!"native" %in% names(d)) d <- d %>% dplyr::left_join(v619_native(), "rowid"); stopifnot(nrow(d) == nrow(DK[[1]]))   # v6.34: no second join (no native.x / native.y)
  d$lag_L <- d$lnb_lag10 * d$L; d$lead_L <- d$lnb_lead10 * d$L; dn <- d %>% dplyr::filter(!is.na(native))
  # v6.34: in the native-born headline "born in the country" is constant (zero variation): its balance regression is not applicable and is not run; it runs only where the trait varies (the full resident sample).
  dplyr::bind_rows(
    cbind(test = "Falsification: years of schooling", v619_ols(d %>% dplyr::filter(!is.na(yrs)), "yrs", "lnb_L", V619_CTL_B)),
    cbind(test = "Placebo: numeracy on ln births of the cohort born 10 years earlier x L", v619_ols(d %>% dplyr::filter(!is.na(lnb_lag10)), "pvnum", "lag_L", V619_CTL_B)),
    cbind(test = "Placebo: numeracy on ln births of the cohort born 10 years later x L", v619_ols(d %>% dplyr::filter(!is.na(lnb_lead10)), "pvnum", "lead_L", V619_CTL_B)),
    cbind(test = "Balance: female", v619_ols(d, "female", "lnb_L", V619_CTL_MAC)),
    if (stats::var(dn$native) > 0) cbind(test = "Balance: born in the country", v619_ols(dn, "native", "lnb_L", V619_CTL_MAC))) }

# ---- G: gradient across three groups (descriptive) ----------------------------------------------------------------------------------------------------------------------------------------------------------
v619_gradient <- function(D, doms = names(DOMS)) {
  DG <- lapply(1:NPV, function(k) { d <- dd(D, k); g <- d[[paste0("pared_imp", k)]]; d$grp <- g; d$bel <- as.numeric(g == 1); d$upp <- as.numeric(g == 2); d$lnb_bel <- d$ln_births * d$bel; d$lnb_upp <- d$ln_births * d$upp; d$lnp_bel <- d[[v619_trt()]] * d$bel; d$lnp_upp <- d[[v619_trt()]] * d$upp; d })
  FE <- "cell + iso3c^grp + iso3c^grp[tr]"; CTL <- paste0("female + ", paste(c(sapply(c("bel", "upp"), function(g) paste0(g, ":", c("ln_gdp_b1", "edu_spend", "unemp_rate")))), collapse = " + "))
  fsF <- function(m) sapply(c("lnp_bel", "lnp_upp"), function(en) { fm <- m$iv_first_stage[[en]]; b <- coef(fm)[c("lnb_bel", "lnb_upp")]; V <- vcov(fm)[c("lnb_bel", "lnb_upp"), c("lnb_bel", "lnb_upp")]; as.numeric(t(b) %*% solve(V) %*% b) / 2 })
  bind_rows(lapply(doms, function(dm) {
    ms <- lapply(1:NPV, function(k) suppressWarnings(feols(as.formula(sprintf("PV%s%d ~ %s | %s | lnp_bel + lnp_upp ~ lnb_bel + lnb_upp", dm, k, CTL, FE)), DG[[k]], weights = ~w, vcov = VC[[CL_HEAD]])))
    nm <- c("fit_lnp_bel", "fit_lnp_upp"); B <- t(sapply(ms, function(m) coef(m)[nm])); V <- t(sapply(ms, function(m) diag(vcov(m))[nm])); Fs <- fsF(ms[[1]])
    data.frame(domain = dm, term = c("below upper secondary", "upper secondary"), b = colMeans(B), se = sqrt(colMeans(V) + (1 + 1 / NPV) * apply(B, 2, var)), F = unname(Fs), N = nrow(DG[[1]]), cells = n_distinct(DG[[1]]$cell), countries = n_distinct(DG[[1]]$iso3c), row.names = NULL) %>% dplyr::mutate(p_t = wald_p(b, se, ncl(DG[[1]]) - 1)) })) }

# ---- R: robustness of the difference (numeracy; Wald and AR with the headline clustering; country omissions use the cells that remain) ------------------------------------------------------------------------------------------------------------------------------------------------
# v6.34: the former native-born row is replaced by the full-resident comparison, which starts from the full resident data D_full (all birthplaces, full-resident weights), never from a function that can only restrict.
v619_robust <- function(D, DK, ar = TRUE, D_full = NULL) {
  loo <- dplyr::bind_rows(lapply(sort(unique(D$iso3c)), function(cc) { Dk <- lapply(DK, function(d) d[d$iso3c != cc, ]); cbind(dropped = cc, v619_diff(Dk, doms = "NUM", ar = ar)) }))
  nt <- cbind(row = "Without the L-specific country trend", v619_diff(DK, fe = V619_FE_NT, doms = "NUM", ar = ar))
  full <- if (!is.null(D_full)) cbind(row = "Full resident sample (all birthplaces, full-resident weights)", v619_diff(v619_DK(D_full), doms = "NUM", ar = ar)) else NULL
  list(loo = loo, notrend = nt, full = full) }

# ---- native-born row of appendix A8 (v6.18 N, the headline function chain; v6.34: no longer called by the reports, kept for outputs/native_born_domains_20261019) -----------------------------------------------------------------------------------------------------------------------------
v619_native_row <- function(D, ar = TRUE) {
  DN <- v619_native_sample(D); fs <- fs_row(DN); ar_s <- if (ar) ar_set(ar_parts(DN, "NUM")) else c(lo = NA_real_, hi = NA_real_, bounded = NA_real_); iv <- pool_fit(DN, "NUM"); nfe <- 2; ncc <- 3; df <- fs$ncl - 1; ci <- wald_ci(iv$b, iv$se_h, df); dfc <- fs$G - 1; ci_c <- wald_ci(iv$b, iv$se_ctry, dfc)
  tibble::tibble(Row = "Native-born respondents only (born in the country, A2_Q03A = 1)", Countries = fs$G, Cells = fs$cells, df_res = fs$cells - nfe * fs$G - ncc, N = fs$N, beta = iv$b, se_h = iv$se_h, se_ctry = iv$se_ctry, df = df, ci_lo = ci[["lo"]], ci_hi = ci[["hi"]], p = wald_p(iv$b, iv$se_h, df), dfc = dfc, ci_c_lo = ci_c[["lo"]], ci_c_hi = ci_c[["hi"]], ncl = fs$ncl,
                 ar_lo = ar_s["lo"], ar_hi = ar_s["hi"], ar_ok = ar_s["bounded"], F_ctry = fs$F_ctry, F_h = fs$F_h, pi = fs$pi, sd = sd_pv(DN, "NUM"), dummies = "") }

# ---- everything for the main text and the appendix --------------------------------------------------------------------------------------------------------------------------------------------------------------
# secs: any of "0" (reproduction), "A" (levels), "B" (within-cell difference), "I" (country-clustered comparison of B), "V", "G", "R".
v619_run <- function(D, secs = "0ABIVGR", verbose = TRUE, ar = TRUE, D_full = NULL) {   # v6.34: D_full = the full resident data, for the full-resident comparison row (R) and the full-sample nativity balance (Vfull)
  say <- function(...) if (verbose) cat(sprintf("[v6.19 %s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n", sep = ""); V <- list(); DK <- v619_DK(D); V$DK1 <- DK[[1]]
  V$share <- c(L1_imp1 = mean(DK[[1]]$L), L1_imp10 = mean(DK[[NPV]]$L), n_L1 = sum(DK[[1]]$L), n_L0 = sum(1 - DK[[1]]$L))
  if (grepl("[0B]", secs)) { say("within-cell difference (B)"); V$B <- v619_diff(DK, ar = ar) }
  if (grepl("A", secs)) { say("levels (A)"); V$A <- v619_levels(DK, ar = ar) }
  if (grepl("I", secs)) { say("country-clustered version (I)"); V$I2 <- v619_diff(DK, cl = "ctry", ar = ar) }
  if (grepl("V", secs)) { say("validity (V)"); V$V <- v619_validity(DK); if (!is.null(D_full)) V$Vfull <- v619_validity(v619_DK(D_full)) }
  if (grepl("G", secs)) { say("gradient (G)"); V$G <- v619_gradient(D) }
  if (grepl("R", secs)) { say("robustness (R)"); V$R <- v619_robust(D, DK, ar = ar, D_full = D_full) }
  say("done"); V }

# ---- tables (Table 4 layout: coefficient with stars, SE in square brackets below, design block at the bottom) -------------------------------------------------------------------------------
v619_cell <- function(b, se, d = 1, p = NULL) c(paste0(formatC(b, format = "f", digits = d), if (is.null(p)) "" else v619_stars_p(p)), paste0("[", formatC(se, format = "f", digits = d), "]"))   # p = NULL: no stars (v6.25 prints the 2SLS coefficients without stars); otherwise stars from the row's own p-value
# v6.30: Table 7 with the 95% Wald interval as the main inference (PTR in levels). `V` from v619_run(..., ar = FALSE) or ar = TRUE (the AR column is not used here); `contrast` and `dptr` = the common contrast (PTR 20 -> 22, 2 pupils per teacher).
v619_table7w <- function(V, D, dptr = 2) {
  doms <- names(DOMS); HD <- c("", unname(DOMS)); mk <- function(lab, x) setNames(data.frame(lab, rbind(x), check.names = FALSE), HD); sdv <- sapply(doms, function(dm) sd_pv(D, dm)); B <- V$B; A <- V$A; df <- B$G[1] - 1
  two <- function(lab, f) { M <- sapply(doms, f); data.frame(c(lab, ""), M, check.names = FALSE) |> setNames(HD) }
  fc <- function(lo, hi, d = 3) sprintf("[%.*f, %.*f]", d, lo, d, hi)
  lv <- function(g) two(if (g == 1) "PTR, parents below upper secondary" else "PTR, other respondents", function(dm) { a <- A[A$L == g & A$domain == dm, ]; v619_cell(a$b, a$se, d = 3, p = a$p_t) })
  fal <- function(i, lab) { v <- V$V[i, ]; M <- cbind(v619_cell(v$b, v$se, 2, p = v$p), c("–", ""), c("–", "")); setNames(data.frame(c(lab, ""), M, check.names = FALSE), HD) }
  body <- rbind(
    mk("Within-cell difference", rep("", 3)),
    two("PTR × parents below upper secondary", function(dm) { b <- B[B$domain == dm, ]; v619_cell(b$diff, b$se, d = 3, p = b$p_t) }),
    mk(sprintf("95%% Wald interval for the difference, t(%d)", df), sapply(doms, function(dm) { b <- B[B$domain == dm, ]; fc(b$ci_lo, b$ci_hi) })),
    mk(sprintf("p-value of the difference, Wald t(%d)", df), sapply(doms, function(dm) sprintf("%.3f", B$p_t[B$domain == dm]))),
    if (!is.null(V$I2)) mk(sprintf("   comparison: SE, clustered by country (%d clusters)", V$I2$G[1]), sapply(doms, function(dm) sprintf("%.3f", V$I2$se[V$I2$domain == dm]))),
    if (!is.null(V$I2)) mk(sprintf("   comparison: 95%% Wald interval, country, t(%d)", V$I2$G[1] - 1), sapply(doms, function(dm) { b <- V$I2[V$I2$domain == dm, ]; fc(b$ci_lo, b$ci_hi) })),
    mk("First stage F (PTR × L on ln births × L), cell clusters", rep(sprintf("%.1f", B$F[1]), 3)),
    mk(sprintf("PTR 20 → 22, difference in SD of the score"), sapply(doms, function(dm) sprintf("%.3f", B$diff[B$domain == dm] * dptr / sdv[[dm]]))),
    mk("   95% Wald interval for that difference, in SD", sapply(doms, function(dm) { b <- B[B$domain == dm, ]; fc(b$ci_lo * dptr / sdv[[dm]], b$ci_hi * dptr / sdv[[dm]]) })),
    mk("Each group separately (headline specification)", rep("", 3)),
    lv(1), mk("   95% Wald interval", sapply(doms, function(dm) { a <- A[A$L == 1 & A$domain == dm, ]; fc(a$ci_lo, a$ci_hi) })), mk("   First stage F", rep(sprintf("%.1f", A$F[A$L == 1][1]), 3)),
    lv(0), mk("   95% Wald interval", sapply(doms, function(dm) { a <- A[A$L == 0 & A$domain == dm, ]; fc(a$ci_lo, a$ci_hi) })), mk("   First stage F", rep(sprintf("%.1f", A$F[A$L == 0][1]), 3)),
    mk("Checks on the difference (numeracy; coefficient on the regressor × L)", rep("", 3)),
    fal(1, "Falsification: years of schooling on ln births × L"), fal(2, "Placebo: numeracy on ln births of the cohort born 10 years earlier × L"), fal(3, "Placebo: numeracy on ln births of the cohort born 10 years later × L"),
    mk("Design", rep("", 3)),
    mk("Fixed effects", rep("cell, country × L, country × L trend", 3)), mk("Observations", rep(format(B$N[1], big.mark = ","), 3)), mk("Countries / cells", rep(sprintf("%d / %d", B$countries[1], B$cells[1]), 3)))
  rownames(body) <- NULL; body }

# v6.31: appendix table A11a with the PTR in levels: the Wald interval is the main number, the AR set a check (V from v619_run(..., ar = TRUE), or ar = FALSE for NA in the AR column).
v619_tableAw <- function(V) {
  loo <- V$R$loo; fc <- function(d) sprintf("[%.3f, %.3f]", d$ci_lo, d$ci_hi)
  fm <- function(d) c(sprintf("%.3f", d$pi), sprintf("%.1f", d$F), sprintf("%.3f", d$diff), sprintf("%.3f", d$se), fc(d), d$AR)
  rows <- rbind(cbind(Run = paste("Without", loo$dropped), do.call(rbind, lapply(seq_len(nrow(loo)), function(i) fm(loo[i, ])))), cbind(Run = "Without the L-specific country trend", rbind(fm(V$R$notrend))), if (!is.null(V$R$full)) cbind(Run = "Full resident sample (all birthplaces, full-resident weights; comparison)", rbind(fm(V$R$full))))
  colnames(rows) <- c("Run", "First stage π", "F, cell", "Difference", "SE (cell)", "95% Wald (cell, t(cells − 1))", "AR 95% set (check, cell)"); as.data.frame(rows) }
