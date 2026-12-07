# v6_cycle1_pulls.R (v6.8, 2 Oct 2026): pulls the series that PIAAC/data/pulls lacks for the three Cycle 1 countries NLD, GRC, SVN, from the SAME sources as the existing pulls (specification note v6.8, (a)).
# Time box 45 minutes; no other source is searched. New files go to PIAAC/data/pulls/c1add/ under the SAME NAMES as the existing files, so the build reads both folders (stepD0_helpers.R: d0_macro(add_dir =), stepT1: t1_series(add_dir =)).
# No existing file is overwritten. Sources: UN WPP 2024 file in pulls (births); UIS API 20062 / 20162 (PTR), 299905 / 299932 (entry age, duration), XGDP.FSGOV (education spending); PWT 11.0 file in pulls and Maddison (OWID file in pulls) for GDP per capita;
# World Bank API SL.UEM.TOTL.NE.ZS (unemployment; AMECO ZUTN already holds the three countries); Eurostat gov_10a_exp GF09 (education spending, the existing COFOG pull).
suppressPackageStartupMessages({library(jsonlite); library(dplyr); library(readxl)})
PU <- file.path(Sys.getenv("PIAAC_DIR", "C:/uni/PADOVA/Thesis/PIAAC"), "data/pulls"); AD <- file.path(PU, "c1add"); dir.create(AD, showWarnings = FALSE); NEW <- c("NLD", "GRC", "SVN"); options(timeout = 120)

# births: UN WPP 2024 (local file), 1950-2010, in persons (as step1_births.R)
wpp <- read.csv(gzfile(file.path(PU, "WPP2024_Demographic_Indicators_Medium.csv.gz"))) %>% filter(ISO3_code %in% NEW, Time >= 1950, Time <= 2010) %>% transmute(iso3c = ISO3_code, year = Time, births_wpp = Births * 1000)
write.csv(wpp, file.path(AD, "births_wpp2024_1950_2010.csv"), row.names = FALSE)

# UIS API (same pattern as the existing pulls: indicator, geoUnit repeated, start, end)
uis <- function(ind, start = 1960, end = 2023) { u <- sprintf("https://api.uis.unesco.org/api/public/data/indicators?indicator=%s&%s&start=%d&end=%d", ind, paste0("geoUnit=", NEW, collapse = "&"), start, end)
  txt <- paste(readLines(u, warn = FALSE), collapse = ""); writeLines(txt, file.path(AD, sprintf("uis_%s.json", ind))); fromJSON(txt)$records }
enr <- uis("20062"); tch <- uis("20162"); ent <- uis("299905"); dur <- uis("299932"); edu <- uis("XGDP.FSGOV")
file.copy(file.path(AD, "uis_299905.json"), file.path(AD, "v5_uis_entry.json"), overwrite = TRUE); file.copy(file.path(AD, "uis_299932.json"), file.path(AD, "v5_uis_dur.json"), overwrite = TRUE)
ptr <- inner_join(enr %>% transmute(iso3c = geoUnit, year, enrol = as.numeric(value)), tch %>% transmute(iso3c = geoUnit, year, teach = as.numeric(value)), c("iso3c", "year")) %>% filter(teach > 0) %>% mutate(ptr_uis = enrol / teach)
write.csv(ptr, file.path(AD, "ptr_uis_20062_20162.csv"), row.names = FALSE); write.csv(edu %>% transmute(iso3c = geoUnit, year, edu_uis = as.numeric(value)), file.path(AD, "edu_uis_XGDP.FSGOV.csv"), row.names = FALSE)

# GDP per capita: PWT 11.0 rgdpna / pop (as step3c_gdp.R), Maddison via OWID (as step3b_controls.R)
pwt <- read_excel(file.path(PU, "pwt110.xlsx"), sheet = "Data") %>% filter(countrycode %in% NEW, year <= 2010) %>% transmute(iso3c = countrycode, year, gdp_pwt = rgdpna / pop) %>% filter(!is.na(gdp_pwt))
write.csv(pwt, file.path(AD, "gdp_pwt110_rgdpna_pop.csv"), row.names = FALSE)
mad <- read.csv(file.path(PU, "owid_maddison.csv")) %>% transmute(iso3c = Code, year = Year, gdp_mad = GDP.per.capita) %>% filter(iso3c %in% NEW)
write.csv(mad, file.path(AD, "gdp_maddison_owid.csv"), row.names = FALSE)

# unemployment: World Bank SL.UEM.TOTL.NE.ZS (as step3a_controls.R)
wb <- function(ind, cc) { r <- fromJSON(sprintf("https://api.worldbank.org/v2/country/%s/indicator/%s?format=json&date=1960:2020&per_page=1000", paste(cc, collapse = ";"), ind)); r[[2]] %>% transmute(iso3c = countryiso3code, year = as.integer(date), value) %>% filter(!is.na(value)) }
une <- wb("SL.UEM.TOTL.NE.ZS", NEW) %>% rename(unemp_wdi = value); write.csv(une, file.path(AD, "unemp_wdi_SL.UEM.TOTL.NE.ZS.csv"), row.names = FALSE)

# education spending, Eurostat COFOG GF09 (% GDP; EL = Greece). Same flat-cube parser as step3b_controls.R.
es_read <- function(j) { ids <- unlist(j$id); sz <- unlist(j$size); idx <- lapply(ids, function(d) { x <- unlist(j$dimension[[d]]$category$index); names(x)[order(x)] }); pos <- as.integer(names(j$value)); val <- as.numeric(unlist(j$value))
  strides <- rev(cumprod(rev(c(sz[-1], 1)))); out <- as.data.frame(lapply(seq_along(ids), function(k) idx[[k]][(pos %/% strides[k]) %% sz[k] + 1]), stringsAsFactors = FALSE); names(out) <- ids; out$value <- val; out }
es <- tryCatch({ u <- "https://ec.europa.eu/eurostat/api/dissemination/statistics/1.0/data/gov_10a_exp?format=JSON&lang=EN&geo=NL&geo=EL&geo=SI&cofog99=GF09&sector=S13&na_item=TE&unit=PC_GDP"
  j <- fromJSON(paste(readLines(u, warn = FALSE), collapse = ""), simplifyVector = FALSE); es_read(j) %>% transmute(iso3c = c(NL = "NLD", EL = "GRC", SI = "SVN")[geo], year = as.integer(time), edu_es = value) %>% filter(!is.na(iso3c), !is.na(edu_es)) }, error = function(e) { message("Eurostat COFOG: ", conditionMessage(e)); NULL })
if (!is.null(es)) write.csv(es, file.path(AD, "edu_eurostat_cofog_GF09.csv"), row.names = FALSE)

# coverage report
rg <- function(d, v) d %>% filter(!is.na(.data[[v]])) %>% group_by(iso3c) %>% summarise(n = n(), first = min(year), last = max(year), .groups = "drop") %>% mutate(series = v)
print(as.data.frame(bind_rows(rg(wpp, "births_wpp"), rg(ptr, "ptr_uis"), rg(edu %>% transmute(iso3c = geoUnit, year, v = as.numeric(value)), "v") %>% mutate(series = "edu_uis"), rg(ent %>% transmute(iso3c = geoUnit, year, v = as.numeric(value)), "v") %>% mutate(series = "entry_age"),
  rg(dur %>% transmute(iso3c = geoUnit, year, v = as.numeric(value)), "v") %>% mutate(series = "duration"), rg(pwt, "gdp_pwt"), rg(mad, "gdp_mad"), rg(une, "unemp_wdi"), if (!is.null(es)) rg(es, "edu_es"))), row.names = FALSE)
