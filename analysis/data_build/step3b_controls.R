# Step 3b: unemployment (WDI + AMECO via DBnomics), education spending (UIS/WDI + Eurostat COFOG), GDP fill (Maddison via OWID)
suppressPackageStartupMessages({library(jsonlite); library(dplyr); library(tidyr)})
P <- file.path(Sys.getenv("PIAAC_DIR", "C:/uni/PADOVA/Thesis/PIAAC"), "data"); PU <- file.path(P,"pulls")
eur <- c("AUT","BEL","HRV","CZE","DNK","GBR","EST","FIN","FRA","DEU","HUN","IRL","ITA","LVA","LTU","NOR","POL","PRT","SVK","ESP","SWE")
Y <- 1957:2006
# --- AMECO unemployment (ZUTN), incl. West Germany D_W ---
j <- fromJSON(file.path(PU,"ameco_zutn.json"))$series$docs
am <- bind_rows(lapply(seq_len(nrow(j)), function(i) tibble(code = sub("[.].*","", j$series_code[i]), year = as.integer(j$period[[i]]), unemp_ameco = suppressWarnings(as.numeric(j$value[[i]]))))) %>% filter(!is.na(unemp_ameco))
am$iso3c <- ifelse(am$code == "D_W", "DEU_W", am$code); am <- am %>% select(iso3c, year, unemp_ameco)
write.csv(am, file.path(PU,"unemp_ameco_ZUTN.csv"), row.names = FALSE)
# --- Eurostat JSON parser (flat cube) ---
es_read <- function(f, keep) {
  j <- fromJSON(file.path(PU,f), simplifyVector = FALSE); ids <- unlist(j$id); sz <- unlist(j$size)
  idx <- lapply(ids, function(d) { x <- unlist(j$dimension[[d]]$category$index); names(x)[order(x)] })
  v <- j$value; pos <- as.integer(names(v)); val <- as.numeric(unlist(v))
  strides <- rev(cumprod(c(1, rev(sz))))[-1]; strides <- rev(cumprod(rev(c(sz[-1], 1))))
  out <- as.data.frame(lapply(seq_along(ids), function(k) idx[[k]][ (pos %/% strides[k]) %% sz[k] + 1 ]), stringsAsFactors = FALSE); names(out) <- ids
  out$value <- val; out
}
ge <- es_read("es_gov_edu.json"); names(ge)
emap <- c(AT="AUT",BE="BEL",HR="HRV",CZ="CZE",DK="DNK",UK="GBR",EE="EST",FI="FIN",FR="FRA",DE="DEU",HU="HUN",IE="IRL",IT="ITA",LV="LVA",LT="LTU",NO="NOR",PL="POL",PT="PRT",SK="SVK",ES="ESP",SE="SWE")
edu_es <- ge %>% transmute(iso3c = emap[geo], year = as.integer(time), edu_es = value) %>% filter(!is.na(iso3c), !is.na(edu_es))
write.csv(edu_es, file.path(PU,"edu_eurostat_cofog_GF09.csv"), row.names = FALSE)
# --- Maddison via OWID (GDP per capita, 2011 intl $) ---
mad <- read.csv(file.path(PU,"owid_maddison.csv")) %>% transmute(iso3c = Code, year = Year, gdp_mad = GDP.per.capita) %>% filter(iso3c %in% c(eur,"DEU_W"))
write.csv(mad, file.path(PU,"gdp_maddison_owid.csv"), row.names = FALSE)

un_w  <- read.csv(file.path(PU,"unemp_wdi_SL.UEM.TOTL.NE.ZS.csv")); edu_u <- read.csv(file.path(PU,"edu_uis_XGDP.FSGOV.csv"))
n_in <- function(d, v) d %>% filter(iso3c %in% eur, year %in% Y, !is.na(.data[[v]])) %>% count(iso3c, name = v)
allc <- tibble(iso3c = eur)
un_union <- bind_rows(un_w %>% transmute(iso3c, year, s = "wdi"), am %>% transmute(iso3c, year, s = "ameco")) %>% filter(iso3c %in% eur, year %in% Y) %>% distinct(iso3c, year) %>% count(iso3c, name = "unemp_union")
edu_union <- bind_rows(edu_u %>% transmute(iso3c, year), edu_es %>% transmute(iso3c, year)) %>% filter(iso3c %in% eur, year %in% Y) %>% distinct(iso3c, year) %>% count(iso3c, name = "edu_union")
cov <- allc %>% left_join(n_in(un_w,"unemp_wdi"), "iso3c") %>% left_join(n_in(am,"unemp_ameco"), "iso3c") %>% left_join(un_union, "iso3c") %>%
  left_join(n_in(edu_u,"edu_uis"), "iso3c") %>% left_join(n_in(edu_es,"edu_es"), "iso3c") %>% left_join(edu_union, "iso3c") %>% left_join(n_in(mad,"gdp_mad"), "iso3c") %>% replace(is.na(.), 0)
options(width=200); cat("Observed years out of", length(Y), "(birth years 1957-2006)\n"); print(as.data.frame(cov), row.names = FALSE)
# agreement WDI vs AMECO unemployment
ag <- inner_join(un_w, am, c("iso3c","year")) %>% filter(iso3c %in% eur) %>% group_by(iso3c) %>% summarise(n = n(), cor = cor(unemp_wdi, unemp_ameco), mean_gap = mean(unemp_wdi - unemp_ameco), max_abs = max(abs(unemp_wdi - unemp_ameco)))
cat("\nWDI vs AMECO unemployment (overlap):\n"); print(as.data.frame(ag %>% mutate(across(where(is.numeric), ~round(., 2)))), row.names = FALSE)
cat("\nAMECO West Germany years:", range(am$year[am$iso3c=="DEU_W"]), "\n")
cat("Eurostat COFOG edu years by country:\n"); print(edu_es %>% group_by(iso3c) %>% summarise(f = min(year), l = max(year), n = n()) %>% as.data.frame(), row.names = FALSE)
write.csv(cov, file.path(P,"step3_controls_coverage.csv"), row.names = FALSE)
