# stepD4a: education spending (SE.XPD.TOTL.GD.ZS) and unemployment (SL.UEM.TOTL.ZS, SL.UEM.TOTL.NE.ZS) values in older WDI editions (WDI Database Archives, source 57) for country-years the pipeline's current series lack.
# Current series = the pipeline's own: education = UIS XGDP.FSGOV, else Eurostat COFOG GF09; unemployment = WDI SL.UEM.TOTL.NE.ZS, else AMECO ZUTN. Edition labelling is aligned by the shift (-1, 0, +1) with most equal values (>= 3 matches, tolerance 0.011).
# New values are kept only if the edition's overlap with the current series is clean (>= 3 matches) and, for education spending, the value is within 25% (log) of the interpolation between the nearest current observations (<= 8 years apart; no screen where there is no bracket would be free-floating, so those are rejected).
# Unemployment: no value screen (rates move fast in the transition) but the edition must match the current series on >= 3 overlapping years. Output: PIAAC/data/stepD4a_controls_new.csv (iso3c, series, year, val, src, vintage, spread), stepD4a_summary.csv
suppressPackageStartupMessages(library(dplyr)); P <- file.path(Sys.getenv("PIAAC_DIR", "C:/uni/PADOVA/Thesis/PIAAC"), "data"); PU <- file.path(P, "pulls")
a <- read.csv(file.path(PU, "wdi_archive_controls.csv")) %>% mutate(version = as.integer(version)) %>% filter(year %in% 1960:2016)
cur_edu <- full_join(read.csv(file.path(PU, "edu_uis_XGDP.FSGOV.csv")), read.csv(file.path(PU, "edu_eurostat_cofog_GF09.csv")), c("iso3c", "year")) %>% transmute(iso3c, year, val = ifelse(!is.na(edu_uis), edu_uis, edu_es)) %>% filter(!is.na(val))
cur_une <- full_join(read.csv(file.path(PU, "unemp_wdi_SL.UEM.TOTL.NE.ZS.csv")), read.csv(file.path(PU, "unemp_ameco_ZUTN.csv")), c("iso3c", "year")) %>% transmute(iso3c, year, val = ifelse(!is.na(unemp_wdi), unemp_wdi, unemp_ameco)) %>% filter(!is.na(val))
cur <- list(SE.XPD.TOTL.GD.ZS = cur_edu, SL.UEM.TOTL.ZS = cur_une, SL.UEM.TOTL.NE.ZS = cur_une)
out <- list()
for (sr in names(cur)) { d0 <- a %>% filter(series == sr) %>% select(iso3c, version, year, value); ref <- cur[[sr]] %>% rename(ref = val)
  sh <- bind_rows(lapply(split(d0, list(d0$iso3c, d0$version), drop = TRUE), function(d) { r <- ref %>% filter(iso3c == d$iso3c[1]); best <- sapply(c(-1, 0, 1), function(s) { m <- inner_join(d %>% mutate(year = year + s), r, "year"); sum(abs(m$value - m$ref) < 0.011) })
    data.frame(iso3c = d$iso3c[1], version = d$version[1], m1 = best[1], m0 = best[2], p1 = best[3]) })) %>% mutate(shift = case_when(pmax(m1, m0, p1) < 3 ~ NA_real_, p1 > pmax(m0, m1) ~ 1, m1 > pmax(m0, p1) ~ -1, TRUE ~ 0))
  al <- d0 %>% inner_join(sh %>% select(iso3c, version, shift), c("iso3c", "version")) %>% filter(!is.na(shift)) %>% mutate(year = year + shift)
  new <- al %>% anti_join(ref, c("iso3c", "year")) %>% group_by(iso3c, year) %>% arrange(desc(version)) %>% summarise(val = first(value), vintage = first(version), n_vint = n(), spread = round(max(value) - min(value), 2), .groups = "drop") %>% mutate(series = sr, src = "WDI archive")
  out[[sr]] <- new }
new <- bind_rows(out)
# screen education spending against the interpolation of the current series
okE <- function(iso, t, v) { x <- cur_edu %>% filter(iso3c == iso); lo <- x %>% filter(year < t) %>% slice_max(year, n = 1); hi <- x %>% filter(year > t) %>% slice_min(year, n = 1); if (!nrow(lo) || !nrow(hi) || hi$year - lo$year > 8) return(NA); abs(log(v) - log(approx(c(lo$year, hi$year), c(lo$val, hi$val), t)$y)) <= 0.25 }
new$accepted <- TRUE; ie <- new$series == "SE.XPD.TOTL.GD.ZS"; new$accepted[ie] <- mapply(okE, new$iso3c[ie], new$year[ie], new$val[ie])
write.csv(new, file.path(P, "stepD4a_controls_archive_candidates.csv"), row.names = FALSE)
cat("candidate new country-years (before screen), by series and country:\n"); print(new %>% group_by(series, iso3c) %>% summarise(n = n(), accepted = sum(accepted %in% TRUE), first = min(year), last = max(year), max_spread = max(spread), .groups = "drop") %>% as.data.frame(), row.names = FALSE)
acc <- new %>% filter(accepted %in% TRUE, year >= 1970, year <= 2012) %>% mutate(series = ifelse(series == "SE.XPD.TOTL.GD.ZS", "edu", "unemp")) %>% group_by(series, iso3c, year) %>% arrange(desc(n_vint)) %>% slice(1) %>% ungroup()
write.csv(acc, file.path(P, "stepD4a_controls_new.csv"), row.names = FALSE)
cat("\naccepted:", nrow(acc), "\n"); print(acc %>% group_by(series, iso3c) %>% summarise(n = n(), years = paste(range(year), collapse = "-"), .groups = "drop") %>% as.data.frame(), row.names = FALSE)
