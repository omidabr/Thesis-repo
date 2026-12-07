# stepT1: cohort-specific primary-school timing (entry age a, duration d) from UIS 299905 / 299932
# Needs: jsonlite, dplyr, tidyr. Reads the cached pulls v5_uis_entry.json and v5_uis_dur.json.

t1_read <- function(pulls, k, nm) jsonlite::fromJSON(file.path(pulls, paste0("v5_uis_", k, ".json")))$records %>%
  dplyr::transmute(iso3c = geoUnit, year, !!nm := as.numeric(value))

# Decision log (step 1): Ireland 1997 entry age 4 is a one-year spike -> use 5 (value from 1998 on)
T1_ENTRY_FIX <- data.frame(iso3c = "IRL", year = 1997L, entry_fix = 5, stringsAsFactors = FALSE)

t1_series <- function(pulls, add_dir = NULL) {   # add_dir: folder holding the same files for further countries (v6.8: pulls/c1add)
  e <- t1_read(pulls, "entry", "entry_uis"); d <- t1_read(pulls, "dur", "dur_uis")
  if (!is.null(add_dir)) { e <- dplyr::bind_rows(e, t1_read(add_dir, "entry", "entry_uis")); d <- dplyr::bind_rows(d, t1_read(add_dir, "dur", "dur_uis")) }
  full_join(e, d, c("iso3c", "year")) %>% left_join(T1_ENTRY_FIX, c("iso3c", "year")) %>%
    mutate(entry = ifelse(!is.na(entry_fix), entry_fix, entry_uis), entry_src = ifelse(!is.na(entry_fix), "UIS, manual fix", "UIS"), dur = dur_uis) %>%
    select(iso3c, year, entry, entry_src, dur)
}

# School-year label convention (decision 1 Oct 2026): UIS labels a school year by the calendar year in which it ENDS (label y = September y-1 .. June y), checked against enrolment and births in
# stepT7_label_convention_check.R. A child born in year b who is age a at the start of school starts in September b + a, i.e. in school-year label b + a + 1 (T1_LABEL_SHIFT = 1).
T1_LABEL_SHIFT <- 1

# Entry age and duration for cohort b: look up both in the school-year label in which the cohort starts primary, b + a + T1_LABEL_SHIFT.
# a is itself read in that label, so a is the entry age consistent with its own start label: entry(b + a + shift) == a.
# Cohorts with no consistent a use the entry age at the age-6 anchor (b + 6 + shift).
# When several ages are self-consistent, the implementation selects the smallest and flags "multiple".
# These are assignment conventions, not observed individual school-entry ages; review flagged cohorts before interpreting timing changes.
# m = label of the middle of primary = (entry_year - b) + (d - 1) / 2 = a + shift + (d - 1) / 2.
t1_cohorts <- function(s, cohorts, shift = T1_LABEL_SHIFT) {
  do.call(rbind, lapply(split(s, s$iso3c), function(x) {
    ent <- setNames(x$entry, x$year); dur <- setNames(x$dur, x$year)
    do.call(rbind, lapply(cohorts, function(b) {
      cand <- sort(unique(na.omit(x$entry))); ok <- cand[vapply(cand, function(a) isTRUE(ent[as.character(b + a + shift)] == a), logical(1))]
      flag <- if (length(ok) == 1) "ok" else if (length(ok) == 0) "none" else "multiple"
      a <- if (length(ok) >= 1) min(ok) else { a0 <- ent[as.character(b + 6 + shift)]; if (is.na(a0)) NA_real_ else a0 }
      yr <- b + a + shift; d <- dur[as.character(yr)]
      data.frame(iso3c = x$iso3c[1], birth_year = b, entry_age = a, entry_year = yr, duration = unname(d), last_year = yr + unname(d) - 1, m = a + shift + (unname(d) - 1) / 2,
                 consistency = flag, src = if (is.na(a) || is.na(d)) "missing" else x$entry_src[match(yr, x$year)])
    }))
  }))
}

# ---- Step 4: treatment and macro controls at the cohort's mid-primary school year ------------------------------------------
# Midpoint label m = a + 1 + (d - 1) / 2 (school-year label of the middle of primary; the 1 is the end-year labelling, see T1_LABEL_SHIFT). Pass a vector as fixed_lag to shift every cohort, e.g. tim$m + 1. A half-year m uses the mean, in levels, of the series in school years
# b + floor(m) and b + ceil(m); PTR and GDP are logged AFTER averaging, education spending and unemployment stay in levels (decisions 1 Oct 2026).
# Fill rule for every series is unchanged: interpolate only between real observations, gaps of at most 4 years, never extrapolate.
t1_fill <- function(df, prim, sec = NULL, years) {
  out <- tidyr::expand_grid(iso3c = unique(df$iso3c), year = years) %>% left_join(df, c("iso3c", "year")) %>% arrange(iso3c, year)
  out$val <- out[[prim]]; if (!is.null(sec)) { i <- is.na(out$val) & !is.na(out[[sec]]); out$val[i] <- out[[sec]][i] }
  out %>% group_by(iso3c) %>% mutate(obs = !is.na(val), prev_y = zoo::na.locf(ifelse(obs, year, NA), na.rm = FALSE), next_y = zoo::na.locf(ifelse(obs, year, NA), na.rm = FALSE, fromLast = TRUE),
    li = if (sum(obs) >= 2) approx(year[obs], val[obs], year, rule = 1)$y else NA_real_, ok = !obs & !is.na(li) & (next_y - prev_y) <= 4, val = ifelse(ok, li, val)) %>% ungroup() %>% select(iso3c, year, val)
}
# Levels by calendar / school year: ptr (UIS, GBR = England DfE chained to UIS after 2000), gdp_pc, edu_spend, unemp_rate
t1_macro <- function(P, ctry, years = 1960:2020) {
  PU <- file.path(P, "pulls")
  uis <- read.csv(file.path(PU, "ptr_uis_20062_20162.csv")) %>% filter(iso3c %in% ctry) %>% select(iso3c, year, ptr_uis)
  ptr <- t1_fill(uis, "ptr_uis", years = years) %>% rename(ptr = val)
  eng <- read.csv(file.path(PU, "ptr_england_dfe_bulletin12_00.csv")); ug <- uis %>% filter(iso3c == "GBR")
  e2000 <- eng$ptr_england[eng$year == 2000]; u2000 <- ug$ptr_uis[ug$year == 2000]
  gbr <- tibble::tibble(year = 1975:2010) %>% left_join(eng, "year") %>% left_join(ug %>% select(year, ptr_uis), "year") %>% transmute(iso3c = "GBR", year, ptr_g = ifelse(!is.na(ptr_england), ptr_england, e2000 * ptr_uis / u2000))
  ptr <- ptr %>% left_join(gbr, c("iso3c", "year")) %>% mutate(ptr = ifelse(iso3c == "GBR", ptr_g, ptr)) %>% select(-ptr_g)
  g <- full_join(read.csv(file.path(PU, "gdp_pwt110_rgdpna_pop.csv")), read.csv(file.path(PU, "gdp_maddison_owid.csv")), c("iso3c", "year")) %>% filter(iso3c %in% ctry) %>% group_by(iso3c) %>% arrange(year) %>%
    mutate(ov = which(!is.na(gdp_pwt) & !is.na(gdp_mad))[1], ratio = ifelse(is.na(ov), NA, gdp_pwt[ov] / gdp_mad[ov]), gdp_mad_sp = gdp_mad * ratio) %>% ungroup()
  gdp <- t1_fill(g %>% select(iso3c, year, gdp_pwt, gdp_mad_sp), "gdp_pwt", "gdp_mad_sp", years) %>% rename(gdp_pc = val)
  edu <- t1_fill(full_join(read.csv(file.path(PU, "edu_uis_XGDP.FSGOV.csv")), read.csv(file.path(PU, "edu_eurostat_cofog_GF09.csv")), c("iso3c", "year")) %>% filter(iso3c %in% ctry), "edu_uis", "edu_es", years) %>% rename(edu_spend = val)
  une <- t1_fill(full_join(read.csv(file.path(PU, "unemp_wdi_SL.UEM.TOTL.NE.ZS.csv")), read.csv(file.path(PU, "unemp_ameco_ZUTN.csv")), c("iso3c", "year")) %>% filter(iso3c %in% ctry), "unemp_wdi", "unemp_ameco", years) %>% rename(unemp_rate = val)
  Reduce(function(x, y) full_join(x, y, c("iso3c", "year")), list(ptr, gdp, edu, une))
}
# Annual treatment panel: one row per country x cohort with the series at b + m (m from `tim`, a t1_cohorts() table). fixed_lag = k replaces m by k (b + k for everything).
t1_treat <- function(macro, tim, fixed_lag = NULL) {
  tim <- tim %>% mutate(m = if (is.null(fixed_lag)) m else fixed_lag, y1 = birth_year + floor(m), y2 = birth_year + ceiling(m))
  at <- function(v) { a <- macro[[v]][match(paste(tim$iso3c, tim$y1), paste(macro$iso3c, macro$year))]; b <- macro[[v]][match(paste(tim$iso3c, tim$y2), paste(macro$iso3c, macro$year))]; (a + b) / 2 }
  tim %>% mutate(ptr = at("ptr"), gdp_pc = at("gdp_pc"), edu_spend = at("edu_spend"), unemp_rate = at("unemp_rate"), ln_ptr = log(ptr), ln_gdp_pc = log(gdp_pc))
}

# 5-year band cells from an annual treatment panel (same rule as stepE9 / stepE13: mean over the window birth years in the band; a variable is kept if >= 60% of those years have it;
# a cell is kept if >= 60% of its years have PTR; a band needs >= 60% of its birth years inside the window). `births` has iso3c, birth_year, ln_births.
T1_B5 <- tibble::tibble(code = 1:10, lo = c(16,20,25,30,35,40,45,50,55,60), hi = c(19,24,29,34,39,44,49,54,59,65))
t1_bands <- function(treat, births, countries, window = 1973:1997, survey_year = 2022, extra = NULL) {
  ann <- treat %>% filter(birth_year %in% window, iso3c %in% countries) %>% left_join(births, c("iso3c", "birth_year")); vars <- c("ln_births", "ln_ptr", "ln_gdp_pc", "edu_spend", "unemp_rate", extra)   # extra: further treat columns averaged over the band (e.g. post-break dummies)
  dplyr::bind_rows(lapply(seq_len(nrow(T1_B5)), function(i) {
    ys_full <- (survey_year - T1_B5$hi[i]):(survey_year - T1_B5$lo[i]); ys <- ys_full[ys_full %in% window]
    if (length(ys) / length(ys_full) < 0.6) return(NULL)
    ann %>% filter(birth_year %in% ys) %>% group_by(iso3c) %>% summarise(band = T1_B5$code[i], age_lo = T1_B5$lo[i], age_hi = T1_B5$hi[i], n_years = length(ys), mid_birth_year = mean(ys),
      across(all_of(vars), list(share = ~mean(!is.na(.x)), mean = ~ if (mean(!is.na(.x)) >= 0.6) mean(.x, na.rm = TRUE) else NA_real_)), .groups = "drop") })) %>%
    rename_with(~sub("_mean$", "", .x), ends_with("_mean")) %>% mutate(keep = ln_ptr_share >= 0.6)
}

# ---- Step 5: windows, primary-population instrument ----------------------------------------------------------------------
# (a) Mean PTR over the cohort's actual primary years b+a .. b+a+d-1 (levels, then log); needs >= T1_MIN_SHARE of the years with a PTR (decision 1 Oct 2026: 75%).
T1_MIN_SHARE <- 0.75
t1_treat_mean <- function(macro, tim, min_share = T1_MIN_SHARE) {
  key <- split(macro$ptr, macro$iso3c); yrs <- split(macro$year, macro$iso3c)
  tim %>% rowwise() %>% mutate(n_obs = sum(!is.na(key[[iso3c]][yrs[[iso3c]] >= entry_year & yrs[[iso3c]] <= last_year])),
    ptr_win = if (n_obs / duration >= min_share) mean(key[[iso3c]][yrs[[iso3c]] >= entry_year & yrs[[iso3c]] <= last_year], na.rm = TRUE) else NA_real_) %>% ungroup() %>% mutate(ln_ptr_win = log(ptr_win))
}
# (b) Primary-population instrument for the cohort's treatment year(s): ln of the number of births of the cohorts in primary school in school year t, taking the cohort's own entry age and duration:
# births t-shift-(a+d-1) .. t-shift-a (shift = T1_LABEL_SHIFT). For t = b+m (m = label midpoint) this is births b-(d-1)/2 .. b+(d-1)/2 (symmetric around b); a half-year m averages the sums (in levels) of the two school-year labels b+floor(m) and b+ceiling(m).
t1_primpop_instrument <- function(births, tim) {   # births: iso3c, year, births (levels)
  S <- function(iso, t, a, d) { v <- births$births[births$iso3c == iso][match((t - T1_LABEL_SHIFT - a - d + 1):(t - T1_LABEL_SHIFT - a), births$year[births$iso3c == iso])]; if (anyNA(v)) NA_real_ else sum(v) }
  tim %>% mutate(y1 = birth_year + floor(m), y2 = birth_year + ceiling(m)) %>% rowwise() %>%
    mutate(z_pp = { s1 <- S(iso3c, y1, entry_age, duration); s2 <- S(iso3c, y2, entry_age, duration); log(mean(c(s1, s2)) / 1e4) }) %>% ungroup()
}
# (c) stepX6's proxy in school-year label t, with the entry age and duration in force in t (UIS 299905 / 299932) instead of a fixed 6-year window t-11..t-6; the window ends at t - shift - a.
t1_primpop_year <- function(births, series) {
  series %>% filter(!is.na(entry), !is.na(dur)) %>% rowwise() %>% mutate(prim_pop = { v <- births$births[births$iso3c == iso3c][match((year - T1_LABEL_SHIFT - entry - dur + 1):(year - T1_LABEL_SHIFT - entry), births$year[births$iso3c == iso3c])]; if (anyNA(v)) NA_real_ else sum(v) }) %>% ungroup() %>%
    select(iso3c, year, prim_pop)
}

# ---- Respondents and band cells for the estimation (same construction as stepE6_main_spec.R) ---------------------------------------
T1_RES5 <- c("CZE","ESP","GBR","IRL","ITA","LTU","LVA","PRT","SVK","DEU")
t1_resp <- function(P, res5 = T1_RES5) {
  cl <- function(x) ifelse(x >= 6, NA, x); imp <- readRDS(file.path(P, "stepE5_pared_imputed.rds"))
  readRDS(file.path(P, "step7_respondents.rds")) %>% mutate(rowid = row_number()) %>% filter(iso3c %in% res5, AGEG5LFS %in% 1:10, !is.na(SPFWT0)) %>%
    mutate(female = ifelse(cl(GENDER_R) == 2, 1, 0), band = AGEG5LFS) %>% filter(!is.na(female)) %>% inner_join(imp %>% select(-iso3c, -pared_obs), "rowid")
}

# ---- Entry cut-off dates (decisions 1 Oct 2026) ------------------------------------------------------------------------------
# f = share of a calendar birth cohort that starts primary one school year later than b + a + 1, because their birthday falls after the legal entry cut-off.
# Sources: Eurydice / national pages (current rules; history mostly not checked), see Table T3 in the Rmd. Germany: 30 June for all cohorts (decision: 0.5 throughout). Ireland: no national cut-off, f = 0, flagged unresolved.
T1_F <- c(ESP = 0, LTU = 0, LVA = 0, ITA = 0, IRL = 0, PRT = 3.5 / 12, CZE = 4 / 12, SVK = 4 / 12, GBR = 4 / 12, DEU = 6 / 12)
# Weighted treatment: (1 - f) * series at label b + m + (1 - f) ... in levels; with m the label midpoint, the series value is (1 - f) * X(b + m) + f * X(b + m + 1), where X(k) is the half-year mean of the two labels around k.
t1_treat_f <- function(macro, tim, f = T1_F) {
  fv <- unname(f[tim$iso3c]); fv[is.na(fv)] <- 0
  a <- t1_treat(macro, tim); b <- t1_treat(macro, tim, fixed_lag = tim$m + 1)
  w <- function(v) (1 - fv) * a[[v]] + fv * b[[v]]
  a %>% mutate(f = fv, ptr = w("ptr"), gdp_pc = w("gdp_pc"), edu_spend = w("edu_spend"), unemp_rate = w("unemp_rate"), ln_ptr = log(ptr), ln_gdp_pc = log(gdp_pc), m_f = m + f)
}
