# Step 2a: PTR = UIS primary enrolment (20062) / primary teachers (20162); WDI fill candidates; duration breaks (299932)
suppressPackageStartupMessages({library(jsonlite); library(dplyr); library(tidyr); library(WDI)})
P <- file.path(Sys.getenv("PIAAC_DIR", "C:/uni/PADOVA/Thesis/PIAAC"), "data")
rd <- function(i) fromJSON(file.path(P,"pulls",paste0("uis_",i,".json")))$records %>%
  transmute(iso3c = geoUnit, year, value = as.numeric(value))
enr <- rd(20062) %>% rename(enrol = value); tch <- rd(20162) %>% rename(teach = value); dur <- rd(299932) %>% rename(duration = value)
uis <- inner_join(enr, tch, by = c("iso3c","year")) %>% filter(teach > 0) %>% mutate(ptr_uis = enrol / teach)
write.csv(uis, file.path(P,"pulls","ptr_uis_20062_20162.csv"), row.names = FALSE)
write.csv(dur, file.path(P,"pulls","uis_primary_duration_299932.csv"), row.names = FALSE)

# WDI PTR, flag values that repeat the previous year exactly (carried forward)
options(timeout = 300)
wf <- file.path(P,"pulls","ptr_wdi_SE.PRM.ENRL.TC.ZS.csv")
wb_get <- function(cc) { u <- paste0("https://api.worldbank.org/v2/country/", cc, "/indicator/SE.PRM.ENRL.TC.ZS?format=json&date=1970:2015&per_page=200")
  r <- fromJSON(u); if (length(r) < 2 || is.null(r[[2]])) return(NULL); data.frame(iso3c = cc, year = as.integer(r[[2]]$date), ptr_wdi = r[[2]]$value) }
if (!file.exists(wf)) write.csv(bind_rows(lapply(unique(uis$iso3c), wb_get)), wf, row.names = FALSE)
wdi <- read.csv(wf) %>% filter(!is.na(ptr_wdi)) %>% arrange(iso3c, year) %>% group_by(iso3c) %>%
  mutate(carried = !is.na(lag(ptr_wdi)) & ptr_wdi == lag(ptr_wdi) & year == lag(year) + 1) %>% ungroup()

W <- 1970:2014     # school years needed for cohorts 1957-2006 at b+8 (UIS starts 1970)
eur <- c("AUT","BEL","HRV","CZE","DNK","GBR","EST","FIN","FRA","DEU","HUN","IRL","ITA","LVA","LTU","NOR","POL","PRT","SVK","ESP","SWE","CHE")
cov <- tibble(iso3c = eur) %>% rowwise() %>% mutate(
  n_uis = sum(unique(uis$year[uis$iso3c == iso3c]) %in% W),
  n_wdi_real = sum(wdi$year[wdi$iso3c == iso3c & !wdi$carried] %in% W),
  n_union = length(union(intersect(uis$year[uis$iso3c==iso3c], W), intersect(wdi$year[wdi$iso3c==iso3c & !wdi$carried], W))),
  uis_first = suppressWarnings(min(uis$year[uis$iso3c==iso3c])), uis_last = suppressWarnings(max(uis$year[uis$iso3c==iso3c]))) %>% ungroup()
options(width = 200); cat("Observed years out of", length(W), "(school years 1970-2014)\n"); print(as.data.frame(cov), row.names = FALSE)
# duration changes
br <- dur %>% filter(iso3c %in% eur) %>% arrange(iso3c, year) %>% group_by(iso3c) %>% filter(duration != lag(duration)) %>%
  summarise(breaks = paste0(year, ": ", lag(duration)[1], "->", duration, collapse = "; "), .groups="drop")
br <- dur %>% filter(iso3c %in% eur) %>% arrange(iso3c, year) %>% group_by(iso3c) %>%
  mutate(prev = lag(duration)) %>% filter(!is.na(prev), prev != duration) %>%
  summarise(breaks = paste0(year, ": ", prev, "->", duration, collapse = "; "), .groups="drop")
cat("\nDuration changes of primary (UIS 299932):\n"); print(as.data.frame(br), row.names = FALSE)
saveRDS(list(uis=uis, wdi=wdi, dur=dur), file.path(P,"pulls","ptr_step2a.rds"))
