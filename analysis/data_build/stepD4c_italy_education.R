# stepD4c: Italy education spending 1990-92 (UIS has 1983-86, 1988, 1993+; gap 1988-93 > 4 years). ISTAT general-government expenditure on education (COFOG function 09) as % of GDP, 1990-2011 (external/ita_education_spending_istat_cofog.csv),
# tracks the UIS series (ratio UIS/ISTAT 0.91-1.01 over 1993-2004). Splice at the first overlap year (1993): value = ISTAT x (UIS 1993 / ISTAT 1993); flagged "spliced". Appended to PIAAC/data/stepD4a_controls_new.csv (series edu).
suppressPackageStartupMessages(library(dplyr)); P <- file.path(Sys.getenv("PIAAC_DIR", "C:/uni/PADOVA/Thesis/PIAAC"), "data")
i <- read.csv(file.path(P, "external", "ita_education_spending_istat_cofog.csv")); u <- read.csv(file.path(P, "pulls", "edu_uis_XGDP.FSGOV.csv")) %>% filter(iso3c == "ITA")
r <- u$edu_uis[u$year == 1993] / i$education_pct_gdp[i$year == 1993]; cat("ratio at 1993:", round(r, 4), "\n")
new <- i %>% filter(year %in% 1990:1992) %>% transmute(series = "edu", iso3c = "ITA", year, val = education_pct_gdp * r, src = "spliced", vintage = NA, n_vint = 1, spread = 0, accepted = TRUE); print(new)
old <- read.csv(file.path(P, "stepD4a_controls_new.csv")) %>% filter(!(iso3c == "ITA" & series == "edu" & year %in% 1990:1992)); write.csv(bind_rows(old, new), file.path(P, "stepD4a_controls_new.csv"), row.names = FALSE)
