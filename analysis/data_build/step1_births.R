# Step 1: annual births 1950-2010, UN WPP 2024, cross-checked vs WDI.
suppressPackageStartupMessages({library(dplyr); library(tidyr); library(WDI)})
DATA_ROOT <- Sys.getenv("PIAAC_DIR", "C:/uni/PADOVA/Thesis/PIAAC")
PULLS     <- file.path(DATA_ROOT, "data", "pulls"); dir.create(PULLS, showWarnings = FALSE, recursive = TRUE)

eur <- c("AUT","BEL","HRV","CZE","DNK","GBR","EST","FIN","FRA","DEU","HUN","IRL","ITA",
         "LVA","LTU","NOR","POL","PRT","SVK","ESP","SWE","CHE")          # NLD left out (no file)
non_eur <- c("CAN","KOR","NZL","JPN","USA","ISR","SGP","CHL")            # robustness only
ctry <- c(eur, non_eur)

# --- UN WPP 2024 (medium variant; 1950-2023 is estimates), Births in thousands ---
wpp_raw <- read.csv(gzfile(file.path(PULLS, "WPP2024_Demographic_Indicators_Medium.csv.gz")))
wpp <- wpp_raw %>% filter(ISO3_code %in% ctry, Time >= 1950, Time <= 2010) %>%
  transmute(iso3c = ISO3_code, year = Time, births_wpp = Births * 1000, source = "WPP2024")
write.csv(wpp, file.path(PULLS, "births_wpp2024_1950_2010.csv"), row.names = FALSE)

# --- WDI: crude birth rate x population (the source used so far), 1960-2010 ---
wdi_file <- file.path(PULLS, "births_wdi_cbr_pop_1950_2010.csv")
if (!file.exists(wdi_file)) {
  w <- WDI(country = ctry, indicator = c(cbr = "SP.DYN.CBRT.IN", pop = "SP.POP.TOTL"),
           start = 1960, end = 2010)
  write.csv(w, wdi_file, row.names = FALSE)
}
wdi <- read.csv(wdi_file) %>% transmute(iso3c, year, births_wdi = cbr * pop / 1000)

d <- full_join(wpp %>% select(iso3c, year, births_wpp), wdi, by = c("iso3c","year")) %>% arrange(iso3c, year)

# --- Coverage: WPP should be complete for every country 1950-2010 ---
cov <- d %>% group_by(iso3c) %>%
  summarise(wpp_years = sum(!is.na(births_wpp)), wpp_min = min(year[!is.na(births_wpp)]),
            wpp_max = max(year[!is.na(births_wpp)]), wdi_years = sum(!is.na(births_wdi)),
            wdi_min = suppressWarnings(min(year[!is.na(births_wdi)])), .groups = "drop")

# --- Cross-check: correlation of levels, of ln, and of ln detrended (country linear trend) ---
detr <- function(y, x) if (sum(!is.na(y)) > 5) resid(lm(y ~ x, na.action = na.exclude)) else rep(NA_real_, length(y))
chk <- d %>% filter(!is.na(births_wpp), !is.na(births_wdi), year >= 1960) %>%
  group_by(iso3c) %>%
  mutate(ln_w = log(births_wpp), ln_d = log(births_wdi),
         dw = detr(ln_w, year), dd = detr(ln_d, year)) %>%
  summarise(n = n(), cor_ln = cor(ln_w, ln_d), cor_detrended = cor(dw, dd),
            mean_ratio = mean(births_wpp / births_wdi),
            max_abs_pct_gap = 100 * max(abs(births_wpp / births_wdi - 1)), .groups = "drop") %>%
  mutate(group = ifelse(iso3c %in% eur, "Europe", "non-Europe"))

write.csv(d, file.path(DATA_ROOT, "data", "step1_births_panel.csv"), row.names = FALSE)
options(width = 200)
cat("\n--- WPP coverage ---\n"); print(as.data.frame(cov), row.names = FALSE)
cat("\n--- WPP vs WDI (1960-2010) ---\n"); print(as.data.frame(chk %>% mutate(across(where(is.numeric), ~round(., 3)))), row.names = FALSE)
cat("\nmin cor_ln (Europe):", min(chk$cor_ln[chk$group=="Europe"]), " min detrended:", min(chk$cor_detrended[chk$group=="Europe"], na.rm = TRUE), "\n")
