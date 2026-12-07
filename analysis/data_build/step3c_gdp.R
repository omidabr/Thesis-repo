# Step 3c: GDP per capita from PWT 11.0 (rgdpna / pop), Maddison ratio-splice for gaps
suppressPackageStartupMessages({library(readxl); library(dplyr)})
P <- file.path(Sys.getenv("PIAAC_DIR", "C:/uni/PADOVA/Thesis/PIAAC"), "data"); PU <- file.path(P,"pulls")
sh <- excel_sheets(file.path(PU,"pwt110.xlsx")); print(sh)
d <- read_excel(file.path(PU,"pwt110.xlsx"), sheet = "Data")
eur <- c("AUT","BEL","HRV","CZE","DNK","GBR","EST","FIN","FRA","DEU","HUN","IRL","ITA","LVA","LTU","NOR","POL","PRT","SVK","ESP","SWE")
pwt <- d %>% filter(countrycode %in% c(eur,"CAN","KOR","NZL","JPN","USA","ISR","SGP","CHL"), year <= 2010) %>%
  transmute(iso3c = countrycode, year, gdp_pwt = rgdpna / pop) %>% filter(!is.na(gdp_pwt))
write.csv(pwt, file.path(PU,"gdp_pwt110_rgdpna_pop.csv"), row.names = FALSE)
Y <- 1957:2006
cnt <- pwt %>% filter(iso3c %in% eur, year %in% Y) %>% group_by(iso3c) %>% summarise(n = n(), first = min(year), last = max(year))
print(as.data.frame(cnt), row.names = FALSE)
# Germany break check
print(pwt %>% filter(iso3c == "DEU", year %in% 1986:1994) %>% as.data.frame())
mad <- read.csv(file.path(PU,"gdp_maddison_owid.csv"))
cmp <- inner_join(pwt, mad, c("iso3c","year")) %>% filter(iso3c %in% eur) %>% group_by(iso3c) %>%
  mutate(d1 = c(NA, diff(log(gdp_pwt))), d2 = c(NA, diff(log(gdp_mad)))) %>% summarise(n = n(), cor_growth = cor(d1, d2, use = "complete.obs"))
cat("\nPWT vs Maddison growth-rate correlation:\n"); print(as.data.frame(cmp %>% mutate(cor_growth = round(cor_growth, 2))), row.names = FALSE)
