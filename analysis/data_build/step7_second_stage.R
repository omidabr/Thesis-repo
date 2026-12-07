# Step 7: second stage, reduced form, falsification, placebo.
# Headline: 5-year bands (16 countries). Benchmark: annual (13 exact-age). Supplementary: 10-year bands (all 21 with cells).
# Spec: country FE + country linear trend (no cohort FE), macro control ln GDP pc, individual controls female + parental education.
# Sample: native-born (A2_Q03a == 1); all-respondent version in the alternatives table. 10 PVs pooled by Rubin's rules, SPFWT0.
# Reporting rule: no-trends estimates shown beside the with-trends ones and labelled confounded; cell- and country-clustered SEs side by side.
suppressPackageStartupMessages({library(dplyr); library(tidyr); library(haven); library(fixest)})
P <- file.path(Sys.getenv("PIAAC_DIR", "C:/uni/PADOVA/Thesis/PIAAC"), "data"); SURVEY_YEAR <- 2022; set.seed(1)
eur <- c("AUT","BEL","HRV","CZE","DNK","GBR","EST","FIN","FRA","DEU","HUN","IRL","ITA","LVA","LTU","NOR","POL","PRT","SVK","ESP","SWE")
west <- c("AUT","BEL","DNK","FIN","FRA","DEU","GBR","IRL","ITA","NOR","PRT","ESP","SWE")
exact <- c("BEL","HRV","CZE","ESP","FIN","GBR","IRL","ITA","LTU","LVA","POL","PRT","SVK"); res5 <- c(exact, "DEU","EST","HUN")
PV <- c(paste0("PVLIT",1:10), paste0("PVNUM",1:10), paste0("PVAPS",1:10))

# ---- respondents (cached) ----
rf <- file.path(P, "step7_respondents.rds")
if (!file.exists(rf)) {
  fs <- list.files(file.path(P, "Second"), pattern = "[.](sav|sas7bdat)$", ignore.case = TRUE, full.names = TRUE)
  fs <- fs[toupper(substr(basename(fs), 4, 6)) %in% eur]
  want <- c("CNTRYID","AGE_R","AGEG5LFS","AGEG10LFS","SPFWT0","GENDER_R","A2_Q03A","PAREDC2","YRSQUALC2","YRSQUALC2_C", PV)
  resp <- bind_rows(lapply(fs, function(f) {
    message("reading ", basename(f))
    d <- if (grepl("sas7bdat$", f, ignore.case = TRUE)) haven::read_sas(f) else { nm0 <- names(haven::read_sav(f, n_max = 0)); haven::read_sav(f, col_select = all_of(nm0[toupper(nm0) %in% toupper(want)])) }
    names(d) <- toupper(names(d)); d <- d[, intersect(want, names(d))]
    d %>% mutate(across(everything(), ~ as.numeric(haven::zap_labels(.x)))) %>% mutate(iso3c = toupper(substr(basename(f), 4, 6)))
  }))
  saveRDS(resp, rf)
}
clean <- function(x) ifelse(x >= 6, NA, x)
resp <- readRDS(rf) %>% filter(!is.na(SPFWT0), !is.na(PVNUM1)) %>% mutate(
  female = ifelse(clean(GENDER_R) == 2, 1, 0), native = ifelse(clean(A2_Q03A) == 1, 1, 0),
  pared_f = factor(ifelse(is.na(clean(PAREDC2)), 0, clean(PAREDC2))),
  yrs = ifelse(!is.na(YRSQUALC2_C), YRSQUALC2_C, ifelse(YRSQUALC2 > 25, NA, YRSQUALC2))) %>% filter(!is.na(female))
cat("schooling variable availability (share non-missing) by country:\n"); print(round(tapply(!is.na(resp$yrs), resp$iso3c, mean), 2))

# ---- macro inputs ----
ann <- read.csv(file.path(P, "macro_rocco_annual.csv"))
b5  <- read.csv(file.path(P, "macro_rocco_band5.csv"))  %>% filter(keep)
b10 <- read.csv(file.path(P, "macro_rocco_band10.csv")) %>% filter(keep)
edu_ok <- read.csv(file.path(P, "step4_coverage_annual.csv")) %>% filter(edu_in_headline) %>% pull(iso3c)
# placebo births: WPP ln births (1950-2010), cohort born 10 years earlier / later
wb <- read.csv(file.path(P, "step1_births_panel.csv")) %>% filter(iso3c %in% eur) %>% transmute(iso3c, year, lnb = log(births_wpp / 1e4))
lnb_at <- function(iso, ys) { v <- wb$lnb[wb$iso3c == iso][match(ys, wb$year[wb$iso3c == iso])]; if (anyNA(v)) NA_real_ else mean(v) }
extra_bands <- function(bd, bands) {
  bd %>% rowwise() %>% mutate(ys = list((SURVEY_YEAR - age_hi):(SURVEY_YEAR - age_lo)),
    lnb_lag10 = lnb_at(iso3c, ys - 10), lnb_lead10 = lnb_at(iso3c, ys + 10)) %>% ungroup() %>% select(-ys)
}
b5x <- extra_bands(b5); b10x <- extra_bands(b10)

mk <- function(r) r %>% mutate(region = ifelse(iso3c %in% west, "West", "Post-communist"), age2 = (SURVEY_YEAR - tr)^2)
D_ann <- resp %>% filter(iso3c %in% exact, !is.na(AGE_R), AGE_R >= 16, AGE_R <= 65) %>% mutate(birth_year = SURVEY_YEAR - AGE_R) %>%
  inner_join(ann %>% mutate(lnb_lag10 = mapply(function(i, y) lnb_at(i, y - 10), iso3c, birth_year), lnb_lead10 = mapply(function(i, y) lnb_at(i, y + 10), iso3c, birth_year)) %>%
             select(iso3c, birth_year, ln_ptr, ln_births, ln_gdp_pc, edu_spend, unemp_rate, lnb_lag10, lnb_lead10), c("iso3c","birth_year")) %>%
  filter(!is.na(ln_ptr), !is.na(ln_births), !is.na(ln_gdp_pc)) %>% mutate(cell = paste(iso3c, birth_year), tr = birth_year, cohort = factor(birth_year)) %>% mk()
D_b5 <- resp %>% filter(iso3c %in% res5, AGEG5LFS %in% 1:10) %>% mutate(band = AGEG5LFS) %>%
  inner_join(b5x %>% select(iso3c, band, tr = mid_birth_year, ln_ptr, ln_births, ln_gdp_pc, edu_spend, unemp_rate, lnb_lag10, lnb_lead10), c("iso3c","band")) %>%
  filter(!is.na(ln_gdp_pc)) %>% mutate(cell = paste(iso3c, band), cohort = factor(band)) %>% mk()
D_b10 <- resp %>% filter(iso3c %in% eur, AGEG10LFS %in% 1:5) %>% mutate(band = AGEG10LFS) %>%
  inner_join(b10x %>% select(iso3c, band, tr = mid_birth_year, ln_ptr, ln_births, ln_gdp_pc, edu_spend, unemp_rate, lnb_lag10, lnb_lead10), c("iso3c","band")) %>%
  filter(!is.na(ln_gdp_pc)) %>% mutate(cell = paste(iso3c, band), cohort = factor(band)) %>% mk()
cat("samples (all respondents / native-born): annual", nrow(D_ann), "/", sum(D_ann$native %in% 1), "; 5y", nrow(D_b5), "/", sum(D_b5$native %in% 1), "; 10y", nrow(D_b10), "/", sum(D_b10$native %in% 1), "\n")

# ---- estimation helpers ----
FE_T <- "iso3c + iso3c[tr]"; FE_N <- "iso3c"; FE_C <- "iso3c + cohort + iso3c[tr]"
CTRL <- "ln_gdp_pc + female + pared_f"
clf <- function(cl) if (cl == "cell") ~cell else ~iso3c
pool <- function(dat, dom, kind, fe = FE_T, ctrl = CTRL, cl = "cell", m = 10) {
  key <- switch(kind, ols = "ln_ptr", rf = "ln_births", iv = "fit_ln_ptr"); bs <- vs <- numeric(m)
  for (i in seq_len(m)) {
    y <- paste0("PV", dom, i)
    fml <- switch(kind, ols = sprintf("%s ~ ln_ptr + %s | %s", y, ctrl, fe), rf = sprintf("%s ~ ln_births + %s | %s", y, ctrl, fe),
                  iv = sprintf("%s ~ %s | %s | ln_ptr ~ ln_births", y, ctrl, fe))
    mod <- feols(as.formula(fml), dat, weights = ~SPFWT0, cluster = clf(cl)); bs[i] <- coef(mod)[key]; vs[i] <- se(mod)[key]^2
  }
  se_ <- sqrt(mean(vs) + (1 + 1/m) * var(bs)); tibble(coef = mean(bs), se = se_, t = mean(bs) / se_)
}
fsF <- function(dat, fe = FE_T, ctrl = CTRL, cl = "cell") { m <- feols(as.formula(sprintf("ln_ptr ~ ln_births + %s | %s", ctrl, fe)), dat, weights = ~SPFWT0, cluster = clf(cl)); unname((coef(m)["ln_births"] / se(m)["ln_births"])^2) }
both <- function(dat, dom, kind, fe = FE_T, ctrl = CTRL) {
  a <- pool(dat, dom, kind, fe, ctrl, "cell"); b <- pool(dat, dom, kind, fe, ctrl, "ctry")
  tibble(coef = a$coef, se_cell = a$se, t_cell = a$t, se_ctry = b$se, t_ctry = b$t,
         F_cell = if (kind == "iv") fsF(dat, fe, ctrl, "cell") else NA_real_, F_ctry = if (kind == "iv") fsF(dat, fe, ctrl, "ctry") else NA_real_)
}

samples <- list(`5-year bands (16 ctry) [HEADLINE]` = D_b5, `annual (13 ctry) [benchmark]` = D_ann, `10-year bands (21 ctry) [supplementary]` = D_b10)
sd_num <- sd(D_b5$PVNUM1[which(D_b5$native == 1)])
# ---- Table 1: main results, native-born ----
t1 <- bind_rows(lapply(names(samples), function(s) { d <- samples[[s]] %>% filter(native == 1)
  bind_rows(lapply(c(TRUE, FALSE), function(tr) bind_rows(lapply(c("NUM","LIT","APS"), function(dom) bind_rows(lapply(c("ols","rf","iv"), function(k)
    both(d, dom, k, if (tr) FE_T else FE_N) %>% mutate(domain = dom, estimator = k, trends = ifelse(tr, "with country trends", "NO trends (confounded)"), sample = s, N = nrow(d), cells = n_distinct(d$cell), countries = n_distinct(d$iso3c)))))))) }))
write.csv(t1, file.path(P, "step7_main_results.csv"), row.names = FALSE)
cat("\n=== Table 1: main results (native-born), numeracy; SD of numeracy =", round(sd_num, 1), "===\n"); options(width = 250)
print(as.data.frame(t1 %>% filter(domain == "NUM") %>% mutate(across(c(coef, se_cell, se_ctry, t_cell, t_ctry), ~round(., 2)), F_cell = round(F_cell, 1), F_ctry = round(F_ctry, 1), sd_units = ifelse(estimator == "iv", round(coef / sd_num, 3), NA)) %>%
  select(sample, trends, estimator, coef, se_cell, t_cell, se_ctry, t_ctry, F_cell, F_ctry, sd_units, N, cells, countries)), row.names = FALSE)
cat("\n--- other domains, 2SLS only ---\n")
print(as.data.frame(t1 %>% filter(domain != "NUM", estimator == "iv") %>% mutate(across(c(coef, se_cell, se_ctry, t_cell, t_ctry), ~round(., 2))) %>% select(sample, trends, domain, coef, se_cell, t_cell, se_ctry, t_ctry)), row.names = FALSE)

# ---- Table 2: alternatives, numeracy 2SLS with trends ----
alt <- function(s, d) {
  ed <- d %>% filter(iso3c %in% edu_ok)
  specs <- list(
    list("native-born, headline", d %>% filter(native == 1), FE_T, CTRL),
    list("all respondents", d, FE_T, CTRL),
    list("+ age^2", d %>% filter(native == 1), FE_T, paste(CTRL, "+ age2")),
    list("+ cohort/band FE", d %>% filter(native == 1), FE_C, CTRL),
    list("+ edu spending (countries >=60% edu)", ed %>% filter(native == 1), FE_T, paste(CTRL, "+ edu_spend")),
    list("West only, D2 (GDP + edu + unemployment)", ed %>% filter(native == 1, region == "West", !is.na(unemp_rate)), FE_T, paste(CTRL, "+ edu_spend + unemp_rate")),
    list("Western Europe only, GDP control", d %>% filter(native == 1, region == "West"), FE_T, CTRL))
  bind_rows(lapply(specs, function(x) if (nrow(x[[2]]) < 500) NULL else both(x[[2]], "NUM", "iv", x[[3]], x[[4]]) %>% mutate(spec = x[[1]], N = nrow(x[[2]]), cells = n_distinct(x[[2]]$cell), countries = n_distinct(x[[2]]$iso3c), sample = s)))
}
t2 <- bind_rows(alt(names(samples)[1], D_b5), alt(names(samples)[2], D_ann), alt(names(samples)[3], D_b10))
write.csv(t2, file.path(P, "step7_alternatives.csv"), row.names = FALSE)
cat("\n=== Table 2: numeracy 2SLS with trends, alternative specifications ===\n")
print(as.data.frame(t2 %>% mutate(across(c(coef, se_cell, se_ctry, t_cell, t_ctry), ~round(., 2)), F_cell = round(F_cell, 1), F_ctry = round(F_ctry, 1)) %>% select(sample, spec, coef, se_cell, t_cell, se_ctry, t_ctry, F_cell, F_ctry, N, cells, countries)), row.names = FALSE)

# ---- Table 3: falsification (years of schooling on own cohort size), native-born ----
fal <- function(s, d) { d <- d %>% filter(native == 1, !is.na(yrs))
  bind_rows(lapply(c(TRUE, FALSE), function(tr) { fe <- if (tr) FE_T else FE_N
    r <- lapply(c("cell", "ctry"), function(cl) { m <- feols(as.formula(sprintf("yrs ~ ln_births + %s | %s", CTRL, fe)), d, weights = ~SPFWT0, cluster = clf(cl)); c(coef(m)["ln_births"], se(m)["ln_births"], pvalue(m)["ln_births"]) })
    tibble(sample = s, trends = ifelse(tr, "with country trends", "NO trends (confounded)"), coef = r[[1]][1], se_cell = r[[1]][2], p_cell = r[[1]][3], se_ctry = r[[2]][2], p_ctry = r[[2]][3], N = nrow(d), countries = n_distinct(d$iso3c)) })) }
t3 <- bind_rows(fal(names(samples)[1], D_b5), fal(names(samples)[2], D_ann), fal(names(samples)[3], D_b10))
write.csv(t3, file.path(P, "step7_falsification.csv"), row.names = FALSE)
cat("\n=== Table 3: falsification, years of schooling on ln births (should be ~0) ===\n"); print(as.data.frame(t3 %>% mutate(across(where(is.numeric), ~round(., 3)))), row.names = FALSE)

# ---- Table 4: placebo, reduced form on numeracy (mean of 10 PVs) with cohort born 10 yrs earlier / later ----
pl <- function(s, d) {
  d <- d %>% filter(native == 1) %>% mutate(pvnum = rowMeans(across(all_of(paste0("PVNUM", 1:10)))))
  vars <- c(own = "ln_births", `born 10 yrs earlier` = "lnb_lag10", `born 10 yrs later` = "lnb_lead10")
  bind_rows(lapply(c(TRUE, FALSE), function(tr) {
    fe <- if (tr) FE_T else FE_N
    bind_rows(lapply(seq_along(vars), function(k) {
      v <- vars[[k]]; dd <- d[!is.na(d[[v]]), ]
      r <- lapply(c("cell", "ctry"), function(cl) { m <- feols(as.formula(sprintf("pvnum ~ %s + %s | %s", v, CTRL, fe)), dd, weights = ~SPFWT0, cluster = clf(cl)); c(coef(m)[v], se(m)[v], pvalue(m)[v]) })
      tibble(sample = s, trends = ifelse(tr, "with country trends", "NO trends (confounded)"), cohort = names(vars)[k],
             coef = r[[1]][1], se_cell = r[[1]][2], p_cell = r[[1]][3], se_ctry = r[[2]][2], p_ctry = r[[2]][3], N = nrow(dd))
    }))
  }))
}
t4 <- bind_rows(pl(names(samples)[1], D_b5), pl(names(samples)[2], D_ann))
write.csv(t4, file.path(P, "step7_placebo.csv"), row.names = FALSE)
cat("\n=== Table 4: placebo, reduced form on numeracy (own vs non-overlapping cohorts) ===\n"); print(as.data.frame(t4 %>% mutate(across(where(is.numeric), ~round(., 3)))), row.names = FALSE)
