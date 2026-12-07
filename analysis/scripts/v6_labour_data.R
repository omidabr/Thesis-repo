# v6_labour_data.R: outcome construction and estimation samples for appendix A11 (labour market outcomes), shared by v6_labour_check.R (Stage 1) and thesis_appendix.Rmd (A11).
# Rules fixed in the project notes. Defines functions only; needs dplyr and the objects of v6_build.R (V6_MIN_RESP, V6_MIN_CELLS).
OUTS <- c(emp = "Employed", unemp = "Unemployed (labour force)", earn_dcl = "Hourly earnings decile")
# lab: the extract PIAAC/cache/v6_labour.rds (rowid, C2_D05, EARNHRBONUSDCLC2) -> rowid, emp, unemp, earn_dcl
lab_build <- function(LAB) LAB %>% mutate(emp = case_when(C2_D05 == 1 ~ 1, C2_D05 %in% 2:3 ~ 0, TRUE ~ NA_real_), unemp = case_when(C2_D05 == 2 ~ 1, C2_D05 == 1 ~ 0, TRUE ~ NA_real_),
                                          earn_dcl = ifelse(EARNHRBONUSDCLC2 %in% 1:10, EARNHRBONUSDCLC2, NA_real_)) %>% select(rowid, emp, unemp, earn_dcl)
# Estimation sample of one outcome (D0 = headline respondents with the outcome columns): valid outcome, cell rule (>= 30 such respondents), country rule (>= 3 such cells),
# senate weight re-normalised within the sample so that every country has total weight 1.
lab_sample <- function(D0, y) { D <- D0 %>% filter(!is.na(.data[[y]])); ok <- D %>% count(cell) %>% filter(n >= V6_MIN_RESP) %>% pull(cell); D <- D %>% filter(cell %in% ok)
  gc <- D %>% distinct(iso3c, cell) %>% count(iso3c) %>% filter(n >= V6_MIN_CELLS) %>% pull(iso3c); D <- D %>% filter(iso3c %in% gc)
  D$w <- D$w_senate / ave(D$w_senate, D$iso3c, FUN = sum); D$pared_f <- factor(D$pared_imp1); D }
