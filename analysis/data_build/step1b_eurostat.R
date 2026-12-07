# Step 1b: Eurostat demo_gind live births vs WPP vs WDI
suppressPackageStartupMessages({library(jsonlite); library(dplyr)})
P <- file.path(Sys.getenv("PIAAC_DIR", "C:/uni/PADOVA/Thesis/PIAAC"), "data")
j <- fromJSON(file.path(P, "pulls", "births_eurostat_demo_gind.json"), simplifyVector = FALSE)
geo <- names(unlist(j$dimension$geo$category$index)); geo_idx <- unlist(j$dimension$geo$category$index)
tm  <- unlist(j$dimension$time$category$index); sz <- unlist(j$size)
v   <- j$value
ids <- as.integer(names(v)); vals <- as.numeric(unlist(v))
# row-major over (freq, indic_de, geo, time)
t_i <- ids %% sz[4]; g_i <- (ids %/% sz[4]) %% sz[3]
es <- tibble(geo = names(geo_idx)[match(g_i, geo_idx)], year = as.integer(names(tm)[match(t_i, tm)]), births_es = vals)
map <- c(AT="AUT",BE="BEL",HR="HRV",CZ="CZE",DK="DNK",UK="GBR",EE="EST",FI="FIN",FR="FRA",DE="DEU",HU="HUN",
         IE="IRL",IT="ITA",LV="LVA",LT="LTU",NO="NOR",PL="POL",PT="PRT",SK="SVK",ES="ESP",SE="SWE",CH="CHE")
es <- es %>% mutate(iso3c = map[geo]) %>% filter(!is.na(iso3c)) %>% select(-geo)
write.csv(es, file.path(P, "pulls", "births_eurostat_1960_2010.csv"), row.names = FALSE)
d <- read.csv(file.path(P, "step1_births_panel.csv")) %>% left_join(es, by = c("iso3c","year"))
write.csv(d, file.path(P, "step1_births_panel.csv"), row.names = FALSE)
detr <- function(y, x) resid(lm(y ~ x, na.action = na.exclude))
cmp <- function(a, b, dat) dat %>% filter(!is.na(.data[[a]]), !is.na(.data[[b]])) %>% group_by(iso3c) %>%
  summarise(n = n(), r = cor(detr(log(.data[[a]]), year), detr(log(.data[[b]]), year)),
            ratio = mean(.data[[a]] / .data[[b]]), .groups = "drop")
o <- cmp("births_wpp","births_es", d) %>% rename(n_es=n, r_wpp_es=r, ratio_wpp_es=ratio) %>%
  left_join(cmp("births_wdi","births_es", d) %>% rename(r_wdi_es=r, ratio_wdi_es=ratio) %>% select(-n), by="iso3c") %>%
  mutate(across(where(is.numeric), ~round(., 3)))
options(width=200); print(as.data.frame(o), row.names = FALSE)
cat("\nEurostat first year by country:\n"); print(es %>% group_by(iso3c) %>% summarise(first=min(year), last=max(year), n=n()) %>% as.data.frame(), row.names=FALSE)
