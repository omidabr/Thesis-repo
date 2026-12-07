# stepD3a: PTR values that older World Bank WDI editions (DataBank "WDI Database Archives", source 57) hold for school years that the current UIS series lacks.
# Input: PIAAC/data/pulls/wdi_archive_primary.csv (all vintages 1989-2026, SE.PRM.ENRL.TC.ZS, SE.PRM.ENRL, SE.PRM.TCHR; pulled with the API, raw cache).
# Labelling: editions before about 2005 label a school year by the calendar year in which it STARTS, current editions by the year in which it ENDS (UIS convention, decision 1 Oct 2026; FIN 1983 in the 1998 edition = 14.68 = FIN 1984 today).
# Every vintage is therefore aligned to the current labelling by the shift s in {-1, 0, +1} that makes most of its values equal to the current edition's values (>= 3 matches needed). Only years missing in the current UIS series are taken.
# Output: PIAAC/data/stepD3a_wdi_archive_ptr_new.csv (iso3c, year, ptr, source, vintage, shift, n_vintages, spread) and stepD3a_vintage_shifts.csv.
suppressPackageStartupMessages(library(dplyr)); P <- file.path(Sys.getenv("PIAAC_DIR", "C:/uni/PADOVA/Thesis/PIAAC"), "data"); PU <- file.path(P, "pulls")
a <- read.csv(file.path(PU, "wdi_archive_primary.csv")) %>% mutate(version = as.integer(version))
uis <- read.csv(file.path(PU, "ptr_uis_20062_20162.csv")) %>% select(iso3c, year, ptr_uis)
ptr <- a %>% filter(series == "SE.PRM.ENRL.TC.ZS") %>% select(iso3c, version, year, value)
# PTR rebuilt from enrolment / teachers where an edition has both but no PTR for that year
en <- a %>% filter(series == "SE.PRM.ENRL") %>% select(iso3c, version, year, enrol = value); te <- a %>% filter(series == "SE.PRM.TCHR") %>% select(iso3c, version, year, teach = value)
ptr2 <- inner_join(en, te, c("iso3c", "version", "year")) %>% mutate(value = enrol / teach) %>% select(iso3c, version, year, value)
ptr <- bind_rows(ptr %>% mutate(kind = "ptr"), anti_join(ptr2, ptr, c("iso3c", "version", "year")) %>% mutate(kind = "enrol/teach"))
ref <- uis %>% filter(!is.na(ptr_uis)) %>% rename(ref = ptr_uis)   # the pipeline series (UIS, end-year labels) is the reference for the labelling
# shift per country x vintage
sh <- bind_rows(lapply(split(ptr, list(ptr$iso3c, ptr$version), drop = TRUE), function(d) { r <- ref %>% filter(iso3c == d$iso3c[1]); best <- sapply(c(-1, 0, 1), function(s) { m <- inner_join(d %>% mutate(year = year + s), r, "year"); sum(abs(m$value - m$ref) < 0.011) })
  data.frame(iso3c = d$iso3c[1], version = d$version[1], n_values = nrow(d), matches_m1 = best[1], matches_0 = best[2], matches_p1 = best[3]) })) %>%
  mutate(shift = case_when(pmax(matches_m1, matches_0, matches_p1) < 3 ~ NA_real_, matches_p1 > pmax(matches_0, matches_m1) ~ 1, matches_m1 > pmax(matches_0, matches_p1) ~ -1, TRUE ~ 0))
write.csv(sh, file.path(P, "stepD3a_vintage_shifts.csv"), row.names = FALSE)
cat("vintage shifts by edition (share of country-vintages with a clear shift):\n"); print(sh %>% group_by(version) %>% summarise(n = n(), shift_p1 = sum(shift == 1, na.rm = TRUE), shift_0 = sum(shift == 0, na.rm = TRUE), shift_m1 = sum(shift == -1, na.rm = TRUE), undetermined = sum(is.na(shift))) %>% filter(shift_p1 > 0 | undetermined > 0) %>% as.data.frame(), row.names = FALSE)
ptr <- ptr %>% filter(year %in% 1960:2016)
al <- ptr %>% inner_join(sh %>% select(iso3c, version, shift), c("iso3c", "version")) %>% filter(!is.na(shift)) %>% mutate(year_cur = year + shift) %>% filter(year_cur %in% 1971:2016)
new <- al %>% anti_join(uis %>% filter(!is.na(ptr_uis)), c("iso3c", "year_cur" = "year")) %>% group_by(iso3c, year_cur) %>% arrange(desc(version)) %>%
  summarise(ptr = first(value), vintage = first(version), shift = first(shift), kind = first(kind), n_vintages = n(), spread = round(max(value) - min(value), 2), .groups = "drop") %>% rename(year = year_cur) %>%
  mutate(source = ifelse(kind == "ptr", "WDI archive", "WDI archive (enrol/teach)")) %>% select(-kind)
write.csv(new, file.path(P, "stepD3a_wdi_archive_ptr_new.csv"), row.names = FALSE)
cat("\nNew country-years (not in current UIS PTR) from archive vintages:\n"); print(new %>% group_by(iso3c) %>% summarise(n_new = n(), years = paste(range(year), collapse = "-"), max_spread = max(spread)) %>% as.data.frame(), row.names = FALSE)
