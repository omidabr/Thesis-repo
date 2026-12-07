# stepD0: helpers shared by the stepD* scripts (data expansion task, 1 Oct 2026). Source after setting P. Nothing here estimates a model.
# Builds on stepT1_primary_timing.R (headline timing and band rules). Differences: (i) series are filled with a source/interpolation flag so that the share of
# interpolated PTR values can be reported per country; (ii) band tables for 5-year and 10-year age bands and for any birth-year window; (iii) respondent counts by band.
suppressPackageStartupMessages({library(dplyr); library(tidyr); library(zoo)})
P  <- file.path(Sys.getenv("PIAAC_DIR", "C:/uni/PADOVA/Thesis/PIAAC"), "data"); PU <- file.path(P, "pulls"); EXT <- file.path(P, "external")
source(file.path(Sys.getenv("THESIS_REPO", "C:/uni/PADOVA/Thesis/thesis-repo"), "analysis/scripts/stepT1_primary_timing.R"))

EU_FILE <- c("AUT","BEL","CHE","CZE","DEU","DNK","ESP","EST","FIN","FRA","GBR","HRV","HUN","IRL","ITA","LTU","LVA","NOR","POL","PRT","SVK","SWE")
BASE10  <- c("CZE","DEU","ESP","GBR","IRL","ITA","LTU","LVA","PRT","SVK")
HEAD_BAND_RULE <- 0.6   # a band cell needs >= 60% of its birth years inside the window, and >= 60% of those with PTR (stepT1 / stepX1 rule)

# Recover original indicator codes lost by the historical archive assembler's generic edu/unemp rename.
# This adds provenance only: no source value, priority or interpolation rule changes.
d0_control_provenance <- function(ctl, candidates = file.path(P, "stepD4a_controls_archive_candidates.csv")) {
  if ("original_indicator" %in% names(ctl)) return(ctl)
  ca <- read.csv(candidates) %>% filter(series %in% c("SE.XPD.TOTL.GD.ZS", "SL.UEM.TOTL.NE.ZS", "SL.UEM.TOTL.ZS")) %>%
    transmute(iso3c, year, val, vintage, original_indicator = series,
              series = ifelse(series == "SE.XPD.TOTL.GD.ZS", "edu", "unemp"))
  keys <- c("iso3c", "year", "val", "vintage", "series")
  stopifnot(!anyDuplicated(ca[, keys]))
  out <- left_join(ctl, ca, keys)
  stopifnot(nrow(out) == nrow(ctl), all(!is.na(out$original_indicator[out$src == "WDI archive"])))
  out
}

# Fill with flag: same rule as t1_fill (interpolate only between real observations, gap between neighbouring observations <= 4 years, never extrapolate), plus `src`
# (the source column that supplied the value: prim / sec / interp) so that shares of interpolated values can be reported.
d0_fill <- function(df, prim, sec = NULL, years = 1960:2020, maxgap = 4) {
  out <- expand_grid(iso3c = unique(df$iso3c), year = years) %>% left_join(df, c("iso3c", "year")) %>% arrange(iso3c, year)
  out$val <- out[[prim]]; out$src <- ifelse(!is.na(out$val), "prim", NA_character_)
  if (!is.null(sec)) { i <- is.na(out$val) & !is.na(out[[sec]]); out$val[i] <- out[[sec]][i]; out$src[i] <- "sec" }
  out %>% group_by(iso3c) %>% mutate(obs = !is.na(val), prev_y = na.locf(ifelse(obs, year, NA), na.rm = FALSE), next_y = na.locf(ifelse(obs, year, NA), na.rm = FALSE, fromLast = TRUE),
    li = if (sum(obs) >= 2) approx(year[obs], val[obs], year, rule = 1)$y else NA_real_, ok = !obs & !is.na(li) & (next_y - prev_y) <= maxgap,
    src = ifelse(ok, "interp", src), val = ifelse(ok, li, val)) %>% ungroup() %>% select(iso3c, year, val, src)
}

# Annual macro levels by school-year label with source flags, for any set of countries. Same sources and rules as t1_macro (UIS PTR, England DfE for GBR, PWT + spliced Maddison,
# UIS / Eurostat COFOG education spending, WDI / AMECO unemployment). `extra` is an optional named list of data frames (iso3c, year, <var>, <var>_src) that overwrite
# a series where they have a value (used for the new sources found in D3/D4): list(ptr = df(iso3c, year, val, src), edu = ..., une = ...).
d0_macro <- function(ctry, years = 1960:2020, extra = NULL, add_dir = NULL) {   # add_dir (v6.8): folder with files of the same names and layout for further countries (pulls/c1add), appended to each source file
  rd <- function(f) { x <- read.csv(file.path(PU, f)); if (!is.null(add_dir) && file.exists(file.path(add_dir, f))) x <- bind_rows(x, read.csv(file.path(add_dir, f))); x }
  uis <- rd("ptr_uis_20062_20162.csv") %>% filter(iso3c %in% ctry) %>% select(iso3c, year, ptr_uis)
  if (!is.null(extra$ptr)) { e <- extra$ptr %>% filter(iso3c %in% ctry) %>% select(iso3c, year, ptr_x = val, src_x = src); uis <- full_join(uis, e, c("iso3c", "year")) %>% mutate(ptr_uis = ifelse(!is.na(ptr_x) & !is.na(src_x) & src_x == "SSB", ptr_x, ifelse(is.na(ptr_uis), ptr_x, ptr_uis))) }   # v6.9: rows flagged "SSB" (Norway national series) override UIS; every other source keeps UIS priority as before   # new real / spliced observations enter BEFORE the interpolation step, with their own source flag
  ptr <- d0_fill(uis, "ptr_uis", years = years)
  if (!is.null(extra$ptr)) ptr <- ptr %>% left_join(uis %>% select(iso3c, year, src_x), c("iso3c", "year")) %>% mutate(src = ifelse(src == "prim" & !is.na(src_x), src_x, src)) %>% select(-src_x)
  eng <- read.csv(file.path(PU, "ptr_england_dfe_bulletin12_00.csv")); ug <- uis %>% filter(iso3c == "GBR")
  e2000 <- eng$ptr_england[eng$year == 2000]; u2000 <- ug$ptr_uis[ug$year == 2000]
  gbr <- tibble(year = 1975:2010) %>% left_join(eng, "year") %>% left_join(ug %>% select(year, ptr_uis), "year") %>% transmute(iso3c = "GBR", year, ptr_g = ifelse(!is.na(ptr_england), ptr_england, e2000 * ptr_uis / u2000), g_src = ifelse(!is.na(ptr_england), "national", "spliced"))
  ptr <- ptr %>% left_join(gbr, c("iso3c", "year")) %>% mutate(src = ifelse(iso3c == "GBR" & !is.na(ptr_g), g_src, src), val = ifelse(iso3c == "GBR" & !is.na(ptr_g), ptr_g, val)) %>% select(-ptr_g, -g_src)
  ptr <- ptr %>% rename(ptr = val, ptr_src = src)
  g <- full_join(rd("gdp_pwt110_rgdpna_pop.csv"), rd("gdp_maddison_owid.csv"), c("iso3c", "year")) %>% filter(iso3c %in% ctry) %>% group_by(iso3c) %>% arrange(year) %>%
    mutate(ov = which(!is.na(gdp_pwt) & !is.na(gdp_mad))[1], ratio = ifelse(is.na(ov), NA, gdp_pwt[ov] / gdp_mad[ov]), gdp_mad_sp = gdp_mad * ratio) %>% ungroup()
  gdp <- d0_fill(g %>% select(iso3c, year, gdp_pwt, gdp_mad_sp), "gdp_pwt", "gdp_mad_sp", years) %>% rename(gdp_pc = val, gdp_src = src)
  # v6.25 (C2): total population (WDI SP.POP.TOTL, pop_tot) and total real GDP = filled GDP per capita x total population (gdp_tot), built from the same files; they enter only the balance rows of Table 2.
  # GDP per working-age person (15-64) = filled GDP per capita x (total population / population 15-64), WDI SP.POP.TOTL and SP.POP.1564.TO (stepD7). The cohort born in b is not in the 15-64 group at its school years, so unlike GDP per capita this denominator does not contain the cohort itself.
  pw <- file.path(PU, "wdi_pop1564_poptotl.csv"); if (file.exists(pw)) gdp <- gdp %>% left_join(read.csv(pw) %>% transmute(iso3c, year, pop_ratio = poptotl / pop1564, poptotl), c("iso3c", "year")) %>% mutate(gdp_wa = gdp_pc * pop_ratio, pop_tot = poptotl, gdp_tot = gdp_pc * poptotl) %>% select(-pop_ratio, -poptotl)
  edu0 <- full_join(rd("edu_uis_XGDP.FSGOV.csv"), rd("edu_eurostat_cofog_GF09.csv"), c("iso3c", "year")) %>% filter(iso3c %in% ctry)
  if (!is.null(extra$edu)) edu0 <- edu0 %>% full_join(extra$edu %>% rename(edu_x = val), c("iso3c", "year")) %>% mutate(edu_uis = ifelse(!is.na(edu_x), edu_x, edu_uis))
  edu <- d0_fill(edu0, "edu_uis", "edu_es", years) %>% rename(edu_spend = val, edu_src = src)
  une0 <- full_join(rd("unemp_wdi_SL.UEM.TOTL.NE.ZS.csv"), rd("unemp_ameco_ZUTN.csv"), c("iso3c", "year")) %>% filter(iso3c %in% ctry)
  une0$unemp_indicator <- ifelse(!is.na(une0$unemp_wdi), "SL.UEM.TOTL.NE.ZS", NA_character_)
  if (!is.null(extra$une)) {
    eu <- extra$une
    if (!"original_indicator" %in% names(eu)) eu$original_indicator <- NA_character_
    une0 <- une0 %>% full_join(eu %>% rename(une_x = val), c("iso3c", "year")) %>%
      mutate(unemp_wdi = ifelse(!is.na(une_x), une_x, unemp_wdi),
             unemp_indicator = ifelse(!is.na(une_x), ifelse(is.na(original_indicator), "supplement: indicator not recorded", original_indicator), unemp_indicator))
  }
  une <- d0_fill(une0, "unemp_wdi", "unemp_ameco", years) %>% rename(unemp_rate = val, unemp_src = src)
  une <- une %>% left_join(une0 %>% select(iso3c, year, unemp_indicator), c("iso3c", "year")) %>%
    mutate(unemp_indicator = case_when(is.na(unemp_rate) ~ NA_character_, unemp_src == "sec" ~ "AMECO ZUTN", unemp_src == "interp" ~ "linear interpolation; inspect endpoint indicators", TRUE ~ unemp_indicator))
  Reduce(function(x, y) full_join(x, y, c("iso3c", "year")), list(ptr, gdp, edu, une))
}

# Treatment panel with flags: value at b+m as in t1_treat (mean in levels of the two labels around a half-year m), plus the share of the used values that are interpolated (0, .5 or 1).
d0_treat <- function(macro, tim, fixed_lag = NULL) {
  tim <- tim %>% mutate(m = if (is.null(fixed_lag)) m else fixed_lag, y1 = birth_year + floor(m), y2 = birth_year + ceiling(m))
  ix <- function(y) match(paste(tim$iso3c, y), paste(macro$iso3c, macro$year))
  at <- function(v) (macro[[v]][ix(tim$y1)] + macro[[v]][ix(tim$y2)]) / 2
  fl <- function(v, lab = "interp") { f <- function(y) ifelse(is.na(macro[[v]][ix(y)]), NA_real_, as.numeric(macro[[v]][ix(y)] == lab)); (f(tim$y1) + f(tim$y2)) / 2 }
  gb <- function(k) macro$gdp_pc[match(paste(tim$iso3c, tim$birth_year - k), paste(macro$iso3c, macro$year))]   # GDP per capita in calendar year b - k (k = 0: birth year; 1: year before): pre-determined with respect to the cohort (stepD7c)
  tim %>% mutate(ln_gdp_b = log(gb(0)), ln_gdp_b1 = log(gb(1)), gdp_wa = if ("gdp_wa" %in% names(macro)) at("gdp_wa") else NA_real_, ln_gdp_wa = log(gdp_wa), ln_gdp_tot = if ("gdp_tot" %in% names(macro)) log(at("gdp_tot")) else NA_real_, ln_pop_tot = if ("pop_tot" %in% names(macro)) log(at("pop_tot")) else NA_real_, ptr = at("ptr"), gdp_pc = at("gdp_pc"), edu_spend = at("edu_spend"), unemp_rate = at("unemp_rate"), ln_ptr = log(ptr), ln_gdp_pc = log(gdp_pc),
                 ptr_interp = fl("ptr_src"), ptr_spliced = fl("ptr_src", "spliced"), ptr_archive = fl("ptr_src", "WDI archive"), ptr_national = fl("ptr_src", "national"), gdp_interp = fl("gdp_src"), gdp_b1_interp = ifelse(is.na(macro$gdp_src[ix(birth_year - 1)]), NA_real_, as.numeric(macro$gdp_src[ix(birth_year - 1)] == "interp")), edu_interp = fl("edu_src"), unemp_interp = fl("unemp_src"))
}

# Band tables. `bands` is a data frame (code, lo, hi) of age bands. Same rule as t1_bands (>= 60% of the band's birth years inside `window`; a variable is kept if >= 60% of the years have it;
# cell kept if >= 60% of the years have PTR) plus the interpolated share of the PTR values actually used in the cell.
D0_B5  <- T1_B5
D0_B10 <- tibble(code = 1:5, lo = c(16, 25, 35, 45, 55), hi = c(24, 34, 44, 54, 65))
d0_bands <- function(treat, births, countries, bands, window = 1973:1997, survey_year = 2022, extra = NULL) {   # extra: further treat columns averaged over the band (v6: post-break dummies)
  # survey_year: one number (Cycle 2: 2022) or a vector named by country (Cycle 1, v6.8: 2011, 2014 or 2017); a vector is handled one survey year at a time
  if (length(survey_year) > 1) return(bind_rows(lapply(unique(survey_year[countries]), function(sy) d0_bands(treat, births, countries[survey_year[countries] == sy], bands, window, sy, extra))))
  ann <-treat %>% filter(iso3c %in% countries) %>% left_join(births, c("iso3c", "birth_year")); vars <- c("ln_births", "ln_ptr", "ln_gdp_pc", "ln_gdp_wa", "ln_gdp_tot", "ln_pop_tot", "ln_gdp_b", "ln_gdp_b1", "edu_spend", "unemp_rate", extra)
  bind_rows(lapply(seq_len(nrow(bands)), function(i) {
    ys_full <- (survey_year - bands$hi[i]):(survey_year - bands$lo[i]); ys <- ys_full[ys_full %in% window]
    if (length(ys) / length(ys_full) < HEAD_BAND_RULE) return(NULL)
    ann %>% filter(birth_year %in% ys) %>% group_by(iso3c) %>% summarise(band = bands$code[i], age_lo = bands$lo[i], age_hi = bands$hi[i], n_years = length(ys), mid_birth_year = mean(ys), n_ptr = sum(!is.na(ln_ptr)),
      ptr_level = { k <- !is.na(ln_ptr); if (mean(k) >= HEAD_BAND_RULE) mean(ptr[k]) else NA_real_ },   # PTR in levels (v6.30): arithmetic mean of the annual mid-primary PTR over exactly the cohort years behind ln_ptr (same valid years, same 60% rule); NOT exp(ln_ptr), which is the geometric mean
      ptr_interp_share = { k <- !is.na(ln_ptr); if (any(k)) mean(ptr_interp[k]) else NA_real_ }, ptr_spliced_share = { k <- !is.na(ln_ptr); if (any(k)) mean(ptr_spliced[k]) else NA_real_ },
      ptr_archive_share = { k <- !is.na(ln_ptr); if (any(k)) mean(ptr_archive[k]) else NA_real_ },
      across(all_of(vars), list(share = ~mean(!is.na(.x)), mean = ~ if (mean(!is.na(.x)) >= HEAD_BAND_RULE) mean(.x, na.rm = TRUE) else NA_real_)), .groups = "drop") })) %>%
    rename_with(~sub("_mean$", "", .x), ends_with("_mean")) %>% mutate(keep = ln_ptr_share >= HEAD_BAND_RULE)
}

# Births (WPP 2024, as in the headline): ln(births / 1e4) by birth year.
d0_births <- function() read.csv(file.path(P, "step1_births_panel.csv")) %>% transmute(iso3c, birth_year = year, ln_births = log(births_wpp / 1e4))

# Age variables of every Cycle 2 file (cached): CNTRYID, AGE_R, AGEG5LFS, AGEG10LFS, SPFWT0, GENDER_R, plus the first plausible values.
d0_agevars <- function(cycle = 2, refresh = FALSE) {
  rf <- file.path(P, sprintf("stepD_agevars_c%d.rds", cycle)); if (file.exists(rf) && !refresh) return(readRDS(rf))
  suppressPackageStartupMessages(library(haven))
  fs <- list.files(file.path(P, if (cycle == 2) "Second" else "First"), pattern = "[.](sav|sas7bdat)$", ignore.case = TRUE, full.names = TRUE)
  want <- c("CNTRYID", "AGE_R", "AGEG5LFS", "AGEG10LFS", "SPFWT0", "GENDER_R", "PVNUM1", "PVLIT1")
  rd <- function(f, ...) if (grepl("sas7bdat$", f, ignore.case = TRUE)) read_sas(f, ...) else read_sav(f, ...)
  r <- bind_rows(lapply(fs, function(f) { nm0 <- names(rd(f, n_max = 0)); d <- rd(f, col_select = all_of(nm0[toupper(nm0) %in% want])); names(d) <- toupper(names(d))
    d %>% mutate(across(everything(), ~ as.numeric(zap_labels(.x)))) %>% mutate(iso3c = toupper(substr(basename(f), 4, 6)), .before = 1) }))
  saveRDS(r, rf); r
}

# ---- first stage on a respondent-by-cell data set (headline specification, stepT12 `stats`, first stage only) -------------------------------------------------------------
# D needs: iso3c, cell, band (cohort index for the two-way cluster), tr (cell mid birth year, for the country linear trend), SPFWT0, female, pared_imp1, ln_ptr, ln_births, ln_gdp_pc, edu_spend, unemp_rate.
# Model: ln PTR ~ ln births + female + parental education + ln GDP pc + education spending + unemployment | country FE + country linear trend, weights SPFWT0; SEs by cell, by country, two-way (country, cohort band).
suppressPackageStartupMessages(library(fixest))
d0_fs <- function(D, ctl = "female + pared_f + ln_gdp_pc + edu_spend + unemp_rate", FE = "iso3c + iso3c[tr]", cellinfo = NULL) {
  D$pared_f <- factor(D$pared_imp1); cl <- list(cell = ~cell, ctry = ~iso3c, tw = ~iso3c + band)
  fsm <- lapply(cl, function(c) feols(as.formula(sprintf("ln_ptr ~ ln_births + %s | %s", ctl, FE)), D, weights = ~SPFWT0, cluster = c))
  Fs <- sapply(fsm, function(x) unname((coef(x)["ln_births"] / se(x)["ln_births"])^2))
  tibble(pi = unname(coef(fsm$cell)["ln_births"]), se_cell = unname(se(fsm$cell)["ln_births"]), se_ctry = unname(se(fsm$ctry)["ln_births"]), se_tw = unname(se(fsm$tw)["ln_births"]),
         F_cell = Fs["cell"], F_ctry = Fs["ctry"], F_tw = Fs["tw"], cells = n_distinct(D$cell), N = nrow(D), countries = n_distinct(D$iso3c),
         ptr_interp_share = if (!is.null(cellinfo)) { k <- cellinfo$cell %in% D$cell; round(weighted.mean(cellinfo$ptr_interp_share[k], cellinfo$n_years[k]), 3) } else NA_real_)
}
# Cells of the headline rule (kept PTR cells with all three controls) from a band table made by d0_bands, with a `cell` label.
d0_headline_cells <- function(b, need = c("ln_gdp_pc", "edu_spend", "unemp_rate")) { k <- b$keep; for (v in need) k <- k & !is.na(b[[v]]); b %>% filter(k) %>% mutate(cell = paste(iso3c, band)) }

# ---- coverage summary under the headline rules, with optional extra series (D3/D4) ------------------------------------------------------------------------------------------
# Per country: resolution used, cells with PTR, cells with PTR + all three controls (headline rule, >= 30 respondents), respondents N, df after FE + trend, and the shares of the PTR values used that are
# interpolated / spliced / from the WDI archive / national. `extra` as in d0_macro. `res_override` = named vector of resolutions (e.g. FRA = "band5" after the D2 recovery).
d0_inventory <- function() read.csv(file.path(Sys.getenv("THESIS_REPO", "C:/uni/PADOVA/Thesis/thesis-repo"), "logs/step0_piaac_inventory-20261001.csv")) %>% filter(iso3c %in% EU_FILE) %>%
  mutate(res = ifelse(pct_AGE_R > 90, "annual", ifelse(pct_AGEG5LFS > 90, "band5", ifelse(pct_AGEG10LFS > 90, "band10", "none"))))
d0_nres <- function(fra_recovered = TRUE) {
  ag <- d0_agevars(2) %>% filter(iso3c %in% EU_FILE, !is.na(SPFWT0))
  n <- bind_rows(ag %>% filter(AGEG5LFS %in% 1:10) %>% count(iso3c, band = AGEG5LFS, name = "n") %>% mutate(bandtype = "band5"), ag %>% filter(AGEG10LFS %in% 1:5) %>% count(iso3c, band = AGEG10LFS, name = "n") %>% mutate(bandtype = "band10"))
  if (fra_recovered) { rec <- readRDS(file.path(P, "stepD2_rec_resp.rds")) %>% filter(file == "FRA", cycle == 2, !is.na(b5_con), !is.na(SPFWT0)); n <- bind_rows(n %>% filter(!(iso3c == "FRA" & bandtype == "band5")), rec %>% count(iso3c = file, band = b5_con, name = "n") %>% mutate(bandtype = "band5")) }
  n
}
d0_cell_summary <- function(extra = NULL, window = 1973:1997, countries = EU_FILE, res_override = c(FRA = "band5"), tim_years = 1957:2006, need = c("ln_gdp_pc", "edu_spend", "unemp_rate")) {
  inv <- d0_inventory(); inv$res[inv$iso3c %in% names(res_override)] <- res_override[inv$iso3c[inv$iso3c %in% names(res_override)]]
  mac <- d0_macro(countries, extra = extra); tim <- t1_cohorts(t1_series(PU), tim_years) %>% filter(iso3c %in% countries)
  miss <- setdiff(countries, unique(tim$iso3c)); if (length(miss)) tim <- bind_rows(tim, expand_grid(iso3c = miss, birth_year = tim_years) %>% mutate(entry_age = NA_real_, entry_year = NA_real_, duration = NA_real_, last_year = NA_real_, m = NA_real_, consistency = "none", src = "missing"))
  treat <- d0_treat(mac, tim); births <- d0_births(); nres <- d0_nres(any(res_override == "band5"))
  C <- bind_rows(lapply(c("band5", "band10"), function(bt) { cs <- inv$iso3c[(inv$res %in% (if (bt == "band5") c("annual", "band5") else "band10")) & inv$iso3c %in% countries]; if (!length(cs)) return(NULL)
    d0_bands(treat, births, cs, if (bt == "band5") D0_B5 else D0_B10, window = window) %>% mutate(bandtype = bt) %>% left_join(nres, c("iso3c", "band", "bandtype")) })) %>% mutate(n = ifelse(is.na(n), 0L, n))
  H <- C %>% filter(keep, n >= 30); for (v in need) H <- H[!is.na(H[[v]]), ]
  s <- H %>% group_by(iso3c, bandtype) %>% summarise(cells = n(), N = sum(n), df = max(n() - 2, 0), interp = round(weighted.mean(ptr_interp_share, n_years), 3), spliced = round(weighted.mean(ptr_spliced_share, n_years), 3), archive = round(weighted.mean(ptr_archive_share, n_years), 3), .groups = "drop")
  C %>% filter(keep, n >= 30) %>% group_by(iso3c) %>% summarise(cells_ptr = n(), .groups = "drop") %>% right_join(tibble(iso3c = countries), "iso3c") %>% left_join(s, "iso3c") %>% mutate(across(c(cells_ptr, cells, N, df), ~ replace_na(.x, 0))) %>% mutate(nonreal = interp + spliced + archive)
}
