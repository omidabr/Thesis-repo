# stepD3d: Finland. UIS has no primary PTR for 1985-1995. National series: Statistics Finland, Statistical Yearbook of Finland (1992 and 1996 volumes, digitised at otos.stat.fi; text read from the OCR layer, numbers in external/fin_primary_lower_stage_yearbooks.csv):
# pupils in grades 1-6 (autumn term) / full-time teachers of the lower stage (ala-aste), autumn 1983-1992. Teacher figures are not published after 1992.
# Splice (decision after checking the levels): UIS FIN is 14.68 in 1984, but the 1998 WDI edition gives 18.01 for school year 1989/90 (label 1990), almost exactly the national 17.78 for that year, while the national series is flat (18.1 -> 17.8) over 1984-90.
# So the UIS/WDI series has a level break between 1984 and 1989 and the 1984 value is on a different basis. Main splice: ratio WDI-archive / national at label 1990 (18.01 / 17.78), held constant. School-year label (UIS: year in which the school year ends) = autumn year + 1.
# Sensitivity ("bridge"): ratio that joins the national series to UIS 1996 (16.50) assuming the national PTR stays at its 1993 level; the 1993-96 drop may be a definitional break (teacher statistics were reorganised after 1992).
# Output: appends spliced values for labels 1985-1993 to PIAAC/data/stepD3_ptr_new.csv (src "spliced"); stepD3_ptr_new_finbridge.csv = same with the bridge ratio. 1994-95 stay gaps (the pipeline interpolates between the 1993 and UIS 1996 values: 3 years, within the 4-year rule).
suppressPackageStartupMessages(library(dplyr)); P <- file.path(Sys.getenv("PIAAC_DIR", "C:/uni/PADOVA/Thesis/PIAAC"), "data")
n <- read.csv(file.path(P, "external", "fin_primary_lower_stage_yearbooks.csv")) %>% filter(!is.na(fulltime_teachers_lower_stage)) %>% transmute(label = autumn_year + 1, nat = pupils_grades_1_6 / fulltime_teachers_lower_stage)
u <- read.csv(file.path(P, "pulls", "ptr_uis_20062_20162.csv")) %>% filter(iso3c == "FIN") %>% select(year, ptr_uis)
anchor <- read.csv(file.path(P, "external", "fin_wdi_archive_anchor.csv")) %>% filter(uis_end_year_label == 1990) %>% pull(value);   # 18.0124: WDI April 1998 edition, school year 1989/90 (external/fin_wdi_archive_anchor.csv)
 r <- anchor / n$nat[n$label == 1990]; u96 <- u$ptr_uis[u$year == 1996]; r_bridge <- u96 / n$nat[n$label == 1993]
cat("ratio at 1990 anchor:", round(r, 4), " bridge ratio:", round(r_bridge, 4), " (UIS 1984 / national 1984 =", round(u$ptr_uis[u$year == 1984] / n$nat[n$label == 1984], 3), ")
")
mk <- function(rr) n %>% filter(!label %in% u$year[!is.na(u$ptr_uis)]) %>% transmute(iso3c = "FIN", year = label, val = nat * rr, src = "spliced")
new <- mk(r); print(new %>% mutate(val = round(val, 2)))
old <- read.csv(file.path(P, "stepD3_ptr_new.csv")) %>% filter(iso3c != "FIN"); write.csv(bind_rows(old, new), file.path(P, "stepD3_ptr_new.csv"), row.names = FALSE); write.csv(bind_rows(old, mk(r_bridge)), file.path(P, "stepD3_ptr_new_finbridge.csv"), row.names = FALSE)
