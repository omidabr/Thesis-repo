# Step 3a: education spending (UIS XGDP.FSGOV + WDI fill) and unemployment (WDI) coverage
suppressPackageStartupMessages({library(jsonlite); library(dplyr); library(tidyr)})
P <- file.path(Sys.getenv("PIAAC_DIR", "C:/uni/PADOVA/Thesis/PIAAC"), "data")
eur <- c("AUT","BEL","HRV","CZE","DNK","GBR","EST","FIN","FRA","DEU","HUN","IRL","ITA","LVA","LTU","NOR","POL","PRT","SVK","ESP","SWE")   # CHE out
Y <- 1957:2006                                   # birth years; controls sit at b (per 21 Sep note)
wb <- function(f, nm) { r <- fromJSON(file.path(P,"pulls",f)); r[[2]] %>% transmute(iso3c = countryiso3code, year = as.integer(date), !!nm := value) %>% filter(iso3c %in% c(eur,"CAN","KOR","NZL","JPN","USA","ISR","SGP","CHL"), !is.na(.data[[nm]])) }
edu_w <- wb("wdi_edu_raw.json", "edu_wdi"); un_w <- wb("wdi_unemp_raw.json", "unemp_wdi")
write.csv(edu_w, file.path(P,"pulls","edu_wdi_SE.XPD.TOTL.GD.ZS.csv"), row.names=FALSE); write.csv(un_w, file.path(P,"pulls","unemp_wdi_SL.UEM.TOTL.NE.ZS.csv"), row.names=FALSE)
edu_u <- fromJSON(file.path(P,"pulls","uis_XGDP.FSGOV.json"))$records %>% transmute(iso3c = geoUnit, year, edu_uis = as.numeric(value))
write.csv(edu_u, file.path(P,"pulls","edu_uis_XGDP.FSGOV.csv"), row.names=FALSE)
cnt <- function(d, v) d %>% filter(iso3c %in% eur, year %in% Y) %>% group_by(iso3c) %>% summarise(n = n(), first = min(year), last = max(year)) %>% rename_with(~paste0(v, c("_n","_first","_last")), c(n, first, last))
cov <- tibble(iso3c = eur) %>% left_join(cnt(edu_u,"edu_uis"), "iso3c") %>% left_join(cnt(edu_w,"edu_wdi"), "iso3c") %>% left_join(cnt(un_w,"unemp_wdi"), "iso3c")
options(width=200); print(as.data.frame(cov), row.names=FALSE)
cat("\nidentical WDI==UIS edu overlap:", mean(abs(inner_join(edu_u, edu_w, c("iso3c","year")) %>% mutate(d = edu_uis - edu_wdi) %>% pull(d)) < 0.01, na.rm=TRUE), "\n")
