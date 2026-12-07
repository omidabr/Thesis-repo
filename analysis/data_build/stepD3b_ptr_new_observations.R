# stepD3b: assemble the new PTR observations found in D3 and screen them. Output PIAAC/data/stepD3_ptr_new.csv (iso3c, year [UIS end-year label], val, src) for use as d0_macro(extra = list(ptr = ...)).
# (1) Portugal: national public 1.o ciclo PTR (PORDATA / DGEEC, external/prt_primary_public_pordata.csv) ratio-spliced into UIS in the years UIS lacks (1988-89, 1995-99): value = national(t) * r(t), where r = UIS / national at the nearest
#     overlap years on each side (linear in t). National series uses START-year labels (UIS: end-year): shift +1 (best correlation, 0.956). 1.o ciclo is grades 1-4, UIS primary is 6 years, so r drifts (0.79-0.94): flagged "spliced".
# (2) WDI archive values (stepD3a) for school years the current UIS lacks, kept only if within 12% (log) of the linear interpolation between the nearest UIS observations on both sides (<= 8 years apart): older editions
#     contain values later deleted, some of which are visibly wrong (e.g. BEL 1983 = 36.2). Flag "WDI archive".
suppressPackageStartupMessages(library(dplyr)); P <- file.path(Sys.getenv("PIAAC_DIR", "C:/uni/PADOVA/Thesis/PIAAC"), "data"); PU <- file.path(P, "pulls")
uis <- read.csv(file.path(PU, "ptr_uis_20062_20162.csv")) %>% select(iso3c, year, ptr_uis) %>% filter(!is.na(ptr_uis))
# --- Portugal splice ---
nat <- read.csv(file.path(P, "external", "prt_primary_public_pordata.csv")) %>% transmute(year = school_year_start + 1, nat = pupils_public_1ciclo / teachers_public_1ciclo)
u <- uis %>% filter(iso3c == "PRT") %>% inner_join(nat, "year") %>% mutate(r = ptr_uis / nat)
gap <- setdiff(nat$year, uis$year[uis$iso3c == "PRT"])
prt <- bind_rows(lapply(gap, function(t) { lo <- u %>% filter(year < t) %>% slice_max(year, n = 1); hi <- u %>% filter(year > t) %>% slice_min(year, n = 1)
  if (!nrow(lo) || !nrow(hi)) return(NULL); r <- approx(c(lo$year, hi$year), c(lo$r, hi$r), t)$y
  data.frame(iso3c = "PRT", year = t, val = nat$nat[nat$year == t] * r, src = "spliced", ratio_lo = lo$r, ratio_hi = hi$r, overlap_lo = lo$year, overlap_hi = hi$year) }))
cat("Portugal spliced years:\n"); print(prt %>% mutate(val = round(val, 2), ratio_lo = round(ratio_lo, 3), ratio_hi = round(ratio_hi, 3)), row.names = FALSE)
# --- archive screen ---
arc <- read.csv(file.path(P, "stepD3a_wdi_archive_ptr_new.csv")) %>% filter(year %in% 1975:2008)
ok <- function(iso, t, v) { x <- uis %>% filter(iso3c == iso); lo <- x %>% filter(year < t) %>% slice_max(year, n = 1); hi <- x %>% filter(year > t) %>% slice_min(year, n = 1)
  if (!nrow(lo) || !nrow(hi) || hi$year - lo$year > 8) return(NA); ref <- approx(c(lo$year, hi$year), c(lo$ptr_uis, hi$ptr_uis), t)$y; abs(log(v) - log(ref)) <= 0.12 }
arc$accepted <- mapply(ok, arc$iso3c, arc$year, arc$ptr)
cat("\nArchive values: accepted / rejected / no bracket:\n"); print(table(arc$iso3c, ifelse(is.na(arc$accepted), "no_bracket", ifelse(arc$accepted, "accepted", "rejected"))))
acc <- arc %>% filter(accepted %in% TRUE, iso3c != "GBR") %>% transmute(iso3c, year, val = ptr, src = "WDI archive")
cat("\nAccepted archive values:\n"); print(acc %>% mutate(val = round(val, 2)) %>% arrange(iso3c, year) %>% as.data.frame(), row.names = FALSE)
new <- bind_rows(acc, prt %>% select(iso3c, year, val, src) %>% anti_join(acc, c("iso3c", "year"))) %>% anti_join(uis, c("iso3c", "year"))   # real archive values take precedence over splices
write.csv(new, file.path(P, "stepD3_ptr_new.csv"), row.names = FALSE); write.csv(arc, file.path(P, "stepD3_archive_screen.csv"), row.names = FALSE)
cat("\nNew observations written:", nrow(new), "\n"); print(table(new$iso3c, new$src))
