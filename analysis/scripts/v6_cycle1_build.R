# v6_cycle1_build.R (v6.8, 2 Oct 2026): the PIAAC Cycle 1 data build for appendix A10. It ESTIMATES NOTHING (spec note v6.8; the only model fitted here is the mice imputation of parental education, the stepD6a / stepE5 model).
# It sources v6_build.R (the Cycle 2 build, with V6_NO_WRITE so that the v6.0 outputs are not touched), then builds the Cycle 1 objects with the same helpers and a survey year per country, and writes
#   PIAAC/data/v6_c1_cells.csv                  A10a: one row per country x 5-year band (bands 3-7 = ages 25-49), every variable, PTR source counts, drop reason, rule flags
#   PIAAC/data/v6_c1_annual_cells.csv           A10b: one row per country x birth year (1975-1985) x cycle: respondents, macro values, coverage flags, country flags
#   PIAAC/cache/v6_c1_respondents.rds           eligible Cycle 1 respondents: plausible values, 10 parental-education imputations, SPFWT0, senate weight, years of schooling, band, birth year
#   PIAAC/cache/v6_c1b_cycle2_respondents.rds   Cycle 2 respondents for A10b: exact age, birth years 1975-1985 (from v6_respondents.rds, unchanged)
#   logs/v6_c1_sample_A10a-<date>.csv, logs/v6_c1_coverage_A10b-<date>.csv   the two sample tables
# Survey year = start year of fieldwork: 2011 (Round 1), 2014 (GRC, LTU, SVN), 2017 (HUN). Series for NLD, GRC, SVN come from pulls/c1add (v6_cycle1_pulls.R).
V6_NO_WRITE <- TRUE; WINDOW <- "v6.0"
source(file.path(Sys.getenv("THESIS_REPO", "C:/uni/PADOVA/Thesis/thesis-repo"), "analysis/scripts/v6_build.R"))   # Cycle 2 objects: CAND, RESP, MAC, TIM, BIRTHS, BIRTHS_LV, EX, v6_treat(), v6_cells(), CELLS
suppressPackageStartupMessages({library(haven); library(mice)})
if (!exists("C1_NOR")) C1_NOR <- FALSE; if (!exists("C1_SUFFIX")) C1_SUFFIX <- ""   # v6.9 check (4 Oct 2026): C1_NOR = TRUE adds Norway's national PTR series (SSB), outputs get C1_SUFFIX in their names so the v6.8 files are not overwritten
PUA <- file.path(PU, "c1add"); LOGD <- file.path(Sys.getenv("THESIS_REPO", "C:/uni/PADOVA/Thesis/thesis-repo"), "logs"); STAMP <- format(Sys.Date(), "%Y%m%d")
C1 <- c("AUT", "BEL", "CZE", "DEU", "DNK", "ESP", "EST", "FIN", "FRA", "GBR", "GRC", "HUN", "IRL", "ITA", "LTU", "NLD", "NOR", "POL", "SVK", "SVN", "SWE")
SY1 <- setNames(ifelse(C1 %in% c("GRC", "LTU", "SVN"), 2014, ifelse(C1 == "HUN", 2017, 2011)), C1)
A10A_BANDS <- 3:7; A10B_COH <- 1975:1985; A10B_MIN_COH <- 8; A10B_MIN_N <- 30

# ---- Cycle 1 respondents (raw, cached) --------------------------------------------------------------------------------------------------------------------------------------
rawf <- file.path(V6_CACHE, "v6_c1_raw.rds")
if (!file.exists(rawf)) {
  want <- c("AGE_R", "AGEG5LFS", "AGEG10LFS", "GENDER_R", "PARED", "YRSQUAL", "SPFWT0", "CNTRYID_E", paste0("PVNUM", 1:10), paste0("PVLIT", 1:10))
  raw <- bind_rows(lapply(C1, function(i) { message("reading Cycle 1 ", i); d <- read_sav(file.path(P, "First", paste0("prg", tolower(i), "p1.sav"))); names(d) <- toupper(names(d)); d <- d[, intersect(want, names(d))]
    d <- d %>% mutate(across(everything(), ~ as.numeric(zap_labels(.x)))); d$iso3c <- i; if (i == "GBR") d <- d %>% filter(CNTRYID_E == 926); d }))   # England only for GBR
  saveRDS(raw, rawf)
}
raw <- readRDS(rawf)
if (!"AGEG10LFS" %in% names(raw)) raw$AGEG10LFS <- NA_real_
r1 <- raw %>% filter(!is.na(SPFWT0), !is.na(PVNUM1), AGEG5LFS %in% 1:10) %>% mutate(female = ifelse(cl6(GENDER_R) == 2, 1, 0), yrs = ifelse(is.na(YRSQUAL) | YRSQUAL > 25, NA, YRSQUAL), pared = cl6(PARED)) %>% filter(!is.na(female)) %>% mutate(rowid = row_number())
message("eligible Cycle 1 respondents: ", nrow(r1)); print(r1 %>% count(iso3c) %>% as.data.frame() %>% t())

# ---- parental education: 10 imputations, the stepD6a / stepE5 model (mice, pmm, m = 10, 5 iterations; predictors country, female, 10-year age band, mean numeracy PV, mean literacy PV) ------------------------------
impf <- file.path(V6_CACHE, "v6_c1_pared_imputed.rds")
if (!file.exists(impf)) {
  age10 <- ifelse(is.na(r1$AGEG10LFS), 1 + (r1$AGEG5LFS - 1) %/% 2, r1$AGEG10LFS)   # AGEG10LFS where the file has it, otherwise derived from the 5-year band (codes 1-2 -> 1, 3-4 -> 2, 5-6 -> 3, 7-8 -> 4, 9-10 -> 5)
  d <- data.frame(pared = r1$pared, country = factor(r1$iso3c), female = r1$female, age10 = age10, pvnum = rowMeans(r1[, paste0("PVNUM", 1:10)]), pvlit = rowMeans(r1[, paste0("PVLIT", 1:10)]))
  message("missing parental education: ", sum(is.na(d$pared)), " of ", nrow(d)); set.seed(20261002)
  imp <- mice(d, m = 10, method = c("pmm", "", "", "", "", ""), maxit = 5, printFlag = FALSE)
  out <- data.frame(rowid = r1$rowid, pared_obs = r1$pared); for (i in 1:10) out[[paste0("pared_imp", i)]] <- complete(imp, i)$pared
  stopifnot(!anyNA(out[, paste0("pared_imp", 1:10)])); saveRDS(out, impf)
}
imp1 <- readRDS(impf)
RESP1 <- r1 %>% inner_join(imp1 %>% select(-pared_obs), "rowid") %>% mutate(band = AGEG5LFS, birth_year = ifelse(is.na(AGE_R), NA, SY1[iso3c] - AGE_R), cell = paste(iso3c, band)) %>%
  select(iso3c, rowid, band, cell, birth_year, SPFWT0, female, yrs, starts_with("pared_imp"), matches("^PV(NUM|LIT)[0-9]+$"))
RESP1$w_senate <- RESP1$SPFWT0 / ave(RESP1$SPFWT0, RESP1$iso3c, FUN = sum)   # senate weight over all eligible respondents of the country (ages 16-65), as in v6
stopifnot(nrow(RESP1) == nrow(r1), abs(sum(RESP1$w_senate) - length(C1)) < 1e-8)
NRESP1 <- RESP1 %>% count(iso3c, band, name = "n")

# ---- Cycle 1 macro series, timing, annual treatment panel (same helpers and rules as v6.0; the pulls for NLD, GRC, SVN are read from pulls/c1add) ------------------------------------------------------------------
EX1 <- EX; if (C1_NOR) EX1$ptr <- bind_rows(EX$ptr, read.csv(file.path(PU, "ptr_nor_ssb_grunnskole.csv")) %>% mutate(src = "SSB"))   # NOR: SSB Table 5.4, grades 1-10 pupils / teachers, school-year label = end year
MAC1 <- d0_macro(C1, extra = EX1, add_dir = PUA); TIM1 <- t1_cohorts(t1_series(PU, add_dir = PUA), 1960:1999) %>% filter(iso3c %in% C1)
nb <- read.csv(file.path(PUA, "births_wpp2024_1950_2010.csv"))
BIRTHS1 <- bind_rows(BIRTHS, nb %>% transmute(iso3c, birth_year = year, ln_births = log(births_wpp / 1e4))); BIRTHS_LV1 <- bind_rows(BIRTHS_LV, nb %>% transmute(iso3c, year, births = births_wpp))
TREAT1 <- v6_treat(mac = MAC1, tim = TIM1, births_lv = BIRTHS_LV1)
# the macro values of a country-year are the same numbers in both cycles (assertion for A10b): Cycle 1 panel against the Cycle 2 panel, shared countries and birth years 1975-1985 (and beyond where both exist)
T2 <- v6_treat(); sh <- intersect(unique(T2$iso3c), unique(TREAT1$iso3c))
cmp <- inner_join(T2 %>% filter(iso3c %in% sh) %>% select(iso3c, birth_year, ln_ptr, ln_gdp_b1, edu_spend, unemp_rate), TREAT1 %>% filter(iso3c %in% sh) %>% select(iso3c, birth_year, ln_ptr, ln_gdp_b1, edu_spend, unemp_rate), c("iso3c", "birth_year"), suffix = c("_c2", "_c1"))
for (v in c("ln_ptr", "ln_gdp_b1", "edu_spend", "unemp_rate")) stopifnot("Cycle 1 and Cycle 2 macro panels disagree" = isTRUE(all.equal(cmp[[paste0(v, "_c2")]], cmp[[paste0(v, "_c1")]], tolerance = 1e-12)))
bc <- inner_join(BIRTHS %>% filter(iso3c %in% sh), BIRTHS1 %>% filter(iso3c %in% sh), c("iso3c", "birth_year")); stopifnot(isTRUE(all.equal(bc$ln_births.x, bc$ln_births.y)))
message("macro panels agree on ", nrow(cmp), " shared country-birth years (", length(sh), " countries)")

# ---- A10a cells: country x 5-year band, bands 3-7 (ages 25-49), the v6.0 cell rule; the "window" 1960-1999 is only the range of cohorts with a treatment panel (it cuts bands 1, 2, 8-10 that are not used; bands 3-7 lie fully inside it) ------------------------------------------------------------------------------------------
CELLS1 <- v6_cells(window = 1960:1999, survey_year = SY1, countries = C1, nresp = NRESP1 %>% filter(band %in% A10A_BANDS), births = BIRTHS1, treat = TREAT1) %>% filter(band %in% A10A_BANDS) %>%
  mutate(survey_year = SY1[iso3c], birth_lo = survey_year - age_hi, birth_hi = survey_year - age_lo,
         reason = case_when(n < V6_MIN_RESP ~ paste0("fewer than ", V6_MIN_RESP, " respondents"), !keep ~ "ln PTR missing for 40% or more of the birth years", is.na(ln_gdp_b1) ~ "ln GDP at b-1 missing", is.na(edu_spend) ~ "education spending missing",
                            is.na(unemp_rate) ~ "unemployment missing", TRUE ~ "kept"))
stopifnot(all(CELLS1$headline == (CELLS1$reason == "kept")))
write.csv(CELLS1, file.path(P, paste0("v6_c1_cells", C1_SUFFIX, ".csv")), row.names = FALSE); saveRDS(RESP1, file.path(V6_CACHE, paste0("v6_c1_respondents", C1_SUFFIX, ".rds")))

# ---- A10a sample table: country x band (kept / dropped and why), N, 3-cell rule, v6.0 status ---------------------------------------------------------------------------------------------------------------
v60 <- CELLS %>% group_by(iso3c) %>% summarise(v60_cells = sum(headline), v60_in = any(in_sample), .groups = "drop")
S10a <- CELLS1 %>% group_by(iso3c) %>% summarise(survey_year = first(survey_year), cells_kept = sum(headline), N_kept = sum(n[headline]), N_all_bands = sum(n), dropped = paste(sprintf("band %d (%s)", band[!headline], reason[!headline]), collapse = "; "), passes_rule = any(in_sample), .groups = "drop") %>%
  left_join(v60, "iso3c") %>% mutate(v60_status = case_when(is.na(v60_cells) ~ "not in v6 (no Cycle 2 file / 10-year bands / no series)", v60_in ~ "in the v6.0 headline", TRUE ~ "out by the rule in v6.0"))
write.csv(CELLS1 %>% select(iso3c, band, survey_year, birth_lo, birth_hi, n, headline, reason, in_sample), file.path(LOGD, paste0("v6_c1_sample_A10a_cells", C1_SUFFIX, "-", STAMP, ".csv")), row.names = FALSE); write.csv(S10a, file.path(LOGD, paste0("v6_c1_sample_A10a", C1_SUFFIX, "-", STAMP, ".csv")), row.names = FALSE)
write.csv(S10a, file.path(P, paste0("v6_c1_sample_A10a", C1_SUFFIX, ".csv")), row.names = FALSE)   # the appendix reads the sample tables from PIAAC/data

# ---- A10b annual cells: country x birth year x cycle, 1975-1985 ----------------------------------------------------------------------------------------------------------------------------------------------------
agk <- function(x) mean(!is.na(x))
exact1 <- RESP1 %>% group_by(iso3c) %>% summarise(exact1 = agk(birth_year), .groups = "drop"); exact2 <- RESP %>% filter(iso3c != "FRA") %>% group_by(iso3c) %>% summarise(exact2 = agk(birth_year), .groups = "drop")   # share of respondents with an observed birth year (France recovered: excluded)
B_ctry <- inner_join(exact1, exact2, "iso3c") %>% filter(exact1 > 0.9, exact2 > 0.9) %>% pull(iso3c)   # AGE_R in both cycles (the inventory's 90% criterion)
n1 <- RESP1 %>% filter(iso3c %in% B_ctry, birth_year %in% A10B_COH) %>% count(iso3c, birth_year, name = "n1"); n2 <- RESP %>% filter(iso3c %in% B_ctry, birth_year %in% A10B_COH) %>% count(iso3c, birth_year, name = "n2")
AN <- expand.grid(iso3c = B_ctry, birth_year = A10B_COH, stringsAsFactors = FALSE) %>% left_join(n1, c("iso3c", "birth_year")) %>% left_join(n2, c("iso3c", "birth_year")) %>% mutate(across(c(n1, n2), ~ ifelse(is.na(.x), 0L, .x))) %>%
  left_join(TREAT1 %>% left_join(BIRTHS1, c("iso3c", "birth_year")) %>% select(iso3c, birth_year, ln_births, ln_ptr, ln_gdp_b1, edu_spend, unemp_rate), c("iso3c", "birth_year")) %>%
  mutate(macro_complete = !is.na(ln_births) & !is.na(ln_ptr) & !is.na(ln_gdp_b1) & !is.na(edu_spend) & !is.na(unemp_rate), covered = macro_complete & n1 >= A10B_MIN_N & n2 >= A10B_MIN_N) %>% arrange(iso3c, birth_year) %>%
  group_by(iso3c) %>% mutate(n_covered = sum(covered), in_a10b = n_covered >= A10B_MIN_COH) %>% ungroup()
AN_long <- bind_rows(AN %>% transmute(iso3c, birth_year, cycle = 1L, n = n1, ln_births, ln_ptr, ln_gdp_b1, edu_spend, unemp_rate, macro_complete, covered, n_covered, in_a10b), AN %>% transmute(iso3c, birth_year, cycle = 2L, n = n2, ln_births, ln_ptr, ln_gdp_b1, edu_spend, unemp_rate, macro_complete, covered, n_covered, in_a10b))
write.csv(AN_long, file.path(P, paste0("v6_c1_annual_cells", C1_SUFFIX, ".csv")), row.names = FALSE)
RESP2B <- RESP %>% filter(iso3c %in% B_ctry, birth_year %in% A10B_COH); saveRDS(RESP2B, file.path(V6_CACHE, paste0("v6_c1b_cycle2_respondents", C1_SUFFIX, ".rds")))
S10b <- AN %>% group_by(iso3c) %>% summarise(cohorts_macro = sum(macro_complete), cohorts_covered = sum(covered), min_n_c1 = min(n1), min_n_c2 = min(n2), N_c1 = sum(n1[covered]), N_c2 = sum(n2[covered]), in_a10b = first(in_a10b), missing = paste(birth_year[!covered], collapse = " "), .groups = "drop")
write.csv(AN %>% select(iso3c, birth_year, n1, n2, macro_complete, covered), file.path(LOGD, paste0("v6_c1_coverage_A10b_cohorts", C1_SUFFIX, "-", STAMP, ".csv")), row.names = FALSE); write.csv(S10b, file.path(LOGD, paste0("v6_c1_coverage_A10b", C1_SUFFIX, "-", STAMP, ".csv")), row.names = FALSE)
write.csv(S10b, file.path(P, paste0("v6_c1_coverage_A10b", C1_SUFFIX, ".csv")), row.names = FALSE)

options(width = 220)
message("\nA10a: ", sum(CELLS1$in_sample), " cells, ", n_distinct(CELLS1$iso3c[CELLS1$in_sample]), " countries pass the 3-cell rule, N = ", sum(CELLS1$n[CELLS1$in_sample]))
print(as.data.frame(S10a %>% select(-dropped)), row.names = FALSE); message("\nA10b candidates (AGE_R in both cycles, not France): ", paste(B_ctry, collapse = " ")); print(as.data.frame(S10b), row.names = FALSE)
