# build_ch3_native.R (19 Oct 2026, v6.34): the sample-dependent Chapter 3 descriptive tables recomputed for the native-born headline sample (respondents born in the survey country).
# Descriptive only: no model is estimated. Run from anywhere:  Rscript thesis-repo/outputs/ch3_data_native/build_ch3_native.R
# Reads the data build (analysis/scripts/v6_build.R with V6_NO_WRITE, so nothing saved is checked or written), the population helper (analysis/scripts/v6_34_sample.R), the full-resident Chapter 3 tables of
# outputs/ch3_data (the sample-independent columns are copied from them and checked), logs/v6_21_c2_full_window_annual_coverage-20261010.csv (annual macro coverage) and PIAAC/data/step7_respondents.rds.
# Writes only to this folder. Sample-independent Chapter 3 outputs (Table 3.4 timing, Table 3.5 panel B cohort series, Figures 3.1-3.3) are unchanged: the 49 cells and
# every macro series are the same under native-born counts (checked here); they are not rebuilt. Since 14 Nov 2026 the PTR source shares of Table 3.1 are recomputed from the current corrected cells (see the Table 3.1 block).
REPO <- Sys.getenv("THESIS_REPO", "C:/uni/PADOVA/Thesis/thesis-repo"); PIAAC <- Sys.getenv("PIAAC_DIR", "C:/uni/PADOVA/Thesis/PIAAC"); OUTD <- file.path(REPO, "outputs/ch3_data_native"); CH3 <- file.path(REPO, "outputs/ch3_data")
suppressPackageStartupMessages(library(dplyr))
setwd(PIAAC); WINDOW <- "v6.0"; V6_NO_WRITE <- TRUE
source(file.path(REPO, "analysis/scripts/v6_build.R")); source(file.path(REPO, "analysis/scripts/v6_34_sample.R"))
V634 <- v634_populations(RESP); v634_use("full"); CF <- CELLS; HCF <- CF %>% filter(in_sample); v634_use("native"); CN_ <- CELLS; HCN <- CN_ %>% filter(in_sample)
stopifnot(identical(sort(HCN$cell), sort(HCF$cell)), sum(HCN$n) == 19063, sum(HCF$n) == 23641)
NAME <- c(CZE = "Czechia", DEU = "Germany", ESP = "Spain", FIN = "Finland", FRA = "France", GBR = "England", HUN = "Hungary", IRL = "Ireland", ITA = "Italy", LTU = "Lithuania", LVA = "Latvia", PRT = "Portugal")
ORDER <- names(NAME); checks <- list()
wr <- function(x, f) write.csv(x, file.path(OUTD, f), row.names = FALSE, na = "")

# ---- Table 3.1: respondents per country (PTR source columns unchanged) ----------------------------------------------------------------------------------------------------------
t1 <- read.csv(file.path(CH3, "table_3_1.csv"), check.names = FALSE, stringsAsFactors = FALSE)
nn <- HCN %>% group_by(iso3c) %>% summarise(cells = n(), N = sum(n), .groups = "drop") %>% mutate(Country = NAME[iso3c])
t1n <- t1 %>% left_join(nn %>% select(Country, cells, N), "Country")
stopifnot(all(t1n$Cells[t1n$Country != "Total"] == t1n$cells[t1n$Country != "Total"]))
t1n$Respondents_full_resident <- t1n$Respondents; t1n$Respondents <- ifelse(t1n$Country == "Total", sum(nn$N), t1n$N); t1n <- t1n %>% select(-cells, -N)
# 14 Nov 2026: the PTR source columns are recomputed from the CURRENT (PTR-corrected, 21 Oct 2026) cells instead of being copied from outputs/ch3_data/table_3_1.csv, which still holds the pre-correction shares
# (88.6 / 8.1 / 3.3%, 13 cells with fills). Same quantities as outputs/ch3_data/build_ch3.py and outputs/ch3_data_native_20261021_ptrfix/refresh_table_3_1.py: shares of the annual PTR inputs (n_ptr, n_ptr_obs, n_ptr_spliced,
# n_ptr_interp of the in-sample cells). The ITA 1997 WDI-archive fill was rejected in the correction, so no accepted archive value remains for Italy (source label "UIS"). Expected pooled shares: 87.76 / 8.09 / 4.15%, 15 cells with fills.
ptr_sh <- HCN %>% group_by(iso3c) %>% summarise(Cells = n(), PTR_inputs = sum(n_ptr), obs = sum(n_ptr_obs), spl = sum(n_ptr_spliced), itp = sum(n_ptr_interp), fill = sum(n_ptr_spliced + n_ptr_interp > 1e-9), .groups = "drop") %>% mutate(Country = NAME[iso3c])
ptr_tot <- ptr_sh %>% summarise(Cells = sum(Cells), PTR_inputs = sum(PTR_inputs), obs = sum(obs), spl = sum(spl), itp = sum(itp), fill = sum(fill)) %>% mutate(Country = "Total")
ptr_sh <- bind_rows(ptr_sh, ptr_tot); stopifnot(all(abs(ptr_sh$obs + ptr_sh$spl + ptr_sh$itp - ptr_sh$PTR_inputs) < 1e-6))
im <- match(t1n$Country, ptr_sh$Country); stopifnot(!anyNA(im), all(t1n$PTR_inputs == round(ptr_sh$PTR_inputs[im])), all(t1n$Cells == ptr_sh$Cells[im]))
t1n$Observed_pct <- 100 * ptr_sh$obs[im] / ptr_sh$PTR_inputs[im]; t1n$Spliced_pct <- 100 * ptr_sh$spl[im] / ptr_sh$PTR_inputs[im]; t1n$Interpolated_pct <- 100 * ptr_sh$itp[im] / ptr_sh$PTR_inputs[im]; t1n$Cells_with_fill <- ptr_sh$fill[im]
t1n$PTR_source_and_territory[t1n$Country == "Italy"] <- "UIS"
tt <- t1n[t1n$Country == "Total", ]; stopifnot(abs(tt$Observed_pct - 87.759) < 0.001, abs(tt$Spliced_pct - 8.091) < 0.001, abs(tt$Interpolated_pct - 4.149) < 0.001, tt$Cells_with_fill == 15)   # thesis section 3.3: 87.8 / 8.1 / 4.1%
wr(t1n, "table_3_1_native.csv"); checks$table_3_1 <- c(total_native = sum(nn$N), total_full = t1$Respondents[t1$Country == "Total"])

# ---- Table 3.2: cells by age resolution, native-born counts ----------------------------------------------------------------------------------------------------------------------
ann <- read.csv(file.path(REPO, "logs/v6_21_c2_full_window_annual_coverage-20261010.csv"))
stopifnot(nrow(ann) == 300, setequal(unique(ann$iso3c), ORDER))
mac <- c("ln_births", "ln_ptr", "ln_gdp_b1", "edu_spend", "unemp_rate")
an <- V634$native %>% filter(!is.na(birth_year)) %>% count(iso3c, birth_year, name = "respondents")          # every eligible native-born respondent with a known birth year (all bands), as the full-resident version
a <- ann %>% left_join(an, c("iso3c", "birth_year")) %>% mutate(respondents = coalesce(respondents, 0L))
annual <- a %>% filter(birth_year >= 1973, birth_year <= 1997, complete.cases(pick(all_of(mac))), respondents >= 30, !iso3c %in% c("DEU", "HUN")) %>% group_by(iso3c) %>% summarise(cells = n(), respondents = sum(respondents), .groups = "drop") %>% filter(cells >= 3)
s7 <- readRDS(file.path(P, "step7_respondents.rds"))
elig <- s7 %>% filter(!is.na(SPFWT0), !is.na(PVNUM1), GENDER_R %in% 1:2)
ten_n_nat <- elig %>% filter(A2_Q03A %in% 1) %>% count(iso3c, band10 = AGEG10LFS, name = "respondents")
ten_n_all <- elig %>% count(iso3c, band10 = AGEG10LFS, name = "respondents")
old_ten <- read.csv(file.path(CH3, "_tenyear_counts.csv")); chk_ten <- old_ten %>% inner_join(ten_n_all, c("iso3c", "band10"), suffix = c("_old", "_new")); stopifnot(all(chk_ten$respondents_old == chk_ten$respondents_new))   # the full-resident counts are reproduced
ann10 <- ann %>% mutate(band10 = ifelse(birth_year >= 1988 & birth_year <= 1997, 3, ifelse(birth_year >= 1978 & birth_year <= 1987, 4, 0))) %>% filter(band10 %in% 3:4)
ten <- ann10 %>% group_by(iso3c, band10) %>% summarise(across(all_of(mac), ~ mean(!is.na(.x))), .groups = "drop") %>% filter(if_all(all_of(mac), ~ .x >= .6)) %>%
  left_join(ten_n_nat, c("iso3c", "band10")) %>% filter(!is.na(respondents), respondents >= 30) %>% group_by(iso3c) %>% summarise(cells = n(), respondents = sum(respondents), .groups = "drop")
five <- HCN %>% group_by(iso3c) %>% summarise(cells = n(), respondents = sum(n), .groups = "drop")
x10 <- read.csv(file.path(CH3, "_tenyear_only_availability.csv"), check.names = FALSE, stringsAsFactors = FALSE)
ISO10 <- c(Austria = "AUT", Denmark = "DNK", Norway = "NOR", Sweden = "SWE")
x10n <- x10 %>% mutate(iso3c = ISO10[Country], band10 = ifelse(Age_group == "25–34", 3, 4)) %>% left_join(ten_n_nat %>% rename(respondents_native = respondents), c("iso3c", "band10")) %>%
  mutate(respondents_native = coalesce(respondents_native, 0L), Macro_complete_native = PTR_years >= 6 & Prebirth_GDP_years >= 6 & Spending_years >= 6 & Unemployment_years >= 6 & respondents_native >= 30)
wr(x10n, "_tenyear_only_availability_native.csv")
x10s <- paste(sapply(unique(x10n$Country), function(cn) sprintf("%s %d/2", cn, sum(x10n$Macro_complete_native[x10n$Country == cn]))), collapse = "; ")
rowr <- function(lab, ct, scope, extra) data.frame(Resolution = lab, Countries = nrow(ct), Respondents = sum(ct$respondents), Cells = sum(ct$cells), Cells_per_country = sprintf("%d–%d", min(ct$cells), max(ct$cells)),
  Cells_after_country_FE_and_trends = sum(pmax(ct$cells - 2, 0)), Country_scope = scope, Additional_tenyear_only_files = extra, check.names = FALSE)
t2n <- rbind(rowr("Annual birth year", annual, "Retained 12-country universe; exact-birth-year countries only", "—"), rowr("Five-year bands (headline)", five, "Retained 12-country universe", "—"), rowr("Ten-year bands", ten, "Retained 12-country universe", x10s))
wr(t2n, "table_3_2_native.csv"); checks$table_3_2 <- t2n

# ---- Table 3.3: country flow, native-born counts; birthplace flow ----------------------------------------------------------------------------------------------------------------
t3 <- read.csv(file.path(CH3, "table_3_3.csv"), check.names = FALSE, stringsAsFactors = FALSE)
ALLISO <- c(NAME, `Belgium (Flanders)` = "BEL", Croatia = "HRV", Estonia = "EST", Poland = "POL", Slovakia = "SVK")
iso_of <- function(cn) { i <- match(cn, NAME); if (!is.na(i)) names(NAME)[i] else unname(c(`Belgium (Flanders)` = "BEL", Croatia = "HRV", Estonia = "EST", Poland = "POL", Slovakia = "SVK")[cn]) }
cn_n <- CN_ %>% filter(headline) %>% group_by(iso3c) %>% summarise(cells = n(), N = sum(n), .groups = "drop")
cf_n <- CF %>% filter(headline) %>% group_by(iso3c) %>% summarise(cells = n(), N = sum(n), .groups = "drop")
t3n <- t3; t3n$Respondents_full_resident <- t3$Respondents_in_those_cells
for (i in seq_len(nrow(t3n))) { iso <- iso_of(t3n$Country[i]); if (is.na(iso) || is.null(iso) || t3n$Macro_complete_cells[i] == 0) next
  f <- cf_n[cf_n$iso3c == iso, ]; nrow_ <- cn_n[cn_n$iso3c == iso, ]
  stopifnot(nrow(f) == 1, f$cells == t3n$Macro_complete_cells[i], f$N == t3n$Respondents_in_those_cells[i])                 # the full-resident table is reproduced from the build
  t3n$Macro_complete_cells[i] <- if (nrow(nrow_)) nrow_$cells else 0L; t3n$Respondents_in_those_cells[i] <- if (nrow(nrow_)) nrow_$N else 0L }
stopifnot(sum(t3n$Respondents_in_those_cells[t3n$Status == "Retained"]) == 19063, sum(t3n$Macro_complete_cells[t3n$Status == "Retained"]) == 49)
wr(t3n, "table_3_3_native.csv")
FLOW <- v634_flow(HCF$cell) %>% mutate(Country = NAME[iso3c]) %>% arrange(match(iso3c, ORDER))
fl <- FLOW %>% transmute(Country, Full_resident = total, Born_in_country = native, Born_abroad = foreign, Birthplace_missing = unknown, Share_born_in_country_pct = 100 * native / total)
fl <- rbind(fl, data.frame(Country = "Total", Full_resident = sum(FLOW$total), Born_in_country = sum(FLOW$native), Born_abroad = sum(FLOW$foreign), Birthplace_missing = sum(FLOW$unknown), Share_born_in_country_pct = 100 * sum(FLOW$native) / sum(FLOW$total)))
stopifnot(fl$Full_resident[fl$Country == "Total"] == 23641, fl$Born_in_country[fl$Country == "Total"] == 19063, fl$Born_abroad[fl$Country == "Total"] == 4215, fl$Birthplace_missing[fl$Country == "Total"] == 363)
wr(fl, "table_3_3b_birthplace_flow.csv")

# ---- Table 3.5 panel A: native-born respondents (the recipe of outputs/ch3_data/respondent_summary.R) -----------------------------------------------------------------------------
resp <- V634$native %>% filter(cell %in% HCN$cell); stopifnot(nrow(resp) == 19063)
s <- s7[resp$rowid, , drop = FALSE]; stopifnot(all(s$iso3c == resp$iso3c), isTRUE(all.equal(as.numeric(s$SPFWT0), resp$SPFWT0)))
wm <- function(x, w) { ok <- is.finite(x) & is.finite(w) & w > 0; if (!any(ok)) return(NA_real_); sum(x[ok] * w[ok]) / sum(w[ok]) }
wsd <- function(x, w) { ok <- is.finite(x) & is.finite(w) & w > 0; if (!any(ok)) return(NA_real_); mu <- wm(x[ok], w[ok]); sqrt(sum(w[ok] * (x[ok] - mu)^2) / sum(w[ok])) }
stats <- function(idx, w) { z <- resp[idx, ]; p <- as.numeric(s7$PAREDC2[z$rowid]); b <- as.numeric(s7$A2_Q03A[z$rowid])
  row <- data.frame(N = nrow(z), Cells = length(unique(z$cell)), female = 100 * wm(z$female, w), plow = 100 * wm(ifelse(p %in% 1:3, as.numeric(p == 1), NA), w), pup = 100 * wm(ifelse(p %in% 1:3, as.numeric(p == 2), NA), w),
                    pter = 100 * wm(ifelse(p %in% 1:3, as.numeric(p == 3), NA), w), pmis = 100 * wm(as.numeric(!(p %in% 1:3)), w), babr = 100 * wm(as.numeric(!is.na(b) & b == 2), w), bmis = 100 * wm(as.numeric(!(b %in% 1:2)), w))
  for (d in c("NUM", "LIT", "APS")) { m <- sapply(1:10, function(i) wm(z[[paste0("PV", d, i)]], w)); sd_ <- sapply(1:10, function(i) wsd(z[[paste0("PV", d, i)]], w)); row[[paste0(d, "_mean")]] <- mean(m); row[[paste0(d, "_sd")]] <- mean(sd_) }
  row }
old5a <- read.csv(file.path(CH3, "table_3_5a_respondents.csv"), check.names = FALSE, stringsAsFactors = FALSE)
rows <- lapply(ORDER, function(iso) { i <- which(resp$iso3c == iso); cbind(Country = NAME[[iso]], stats(i, resp$SPFWT0[i])) })
w_eq <- resp$SPFWT0 / ave(resp$SPFWT0, resp$iso3c, FUN = sum)                              # equal country mass in the retained sample, descriptive pooling only (not the regression weight)
rows[[length(rows) + 1]] <- cbind(Country = "Equal-country pooled", stats(seq_len(nrow(resp)), w_eq))
P5 <- bind_rows(rows); P5$`Nominal birth years` <- old5a$`Nominal birth years`[match(P5$Country, old5a$Country)]
t5a <- P5 %>% transmute(Country, N, Cells, `Nominal birth years`, `Numeracy mean` = NUM_mean, `Numeracy SD` = NUM_sd, `Literacy mean` = LIT_mean, `Literacy SD` = LIT_sd, `APS mean` = APS_mean, `APS SD` = APS_sd,
  `Female %` = female, `Parent below upper sec %` = plow, `Parent upper sec %` = pup, `Parent tertiary %` = pter, `Parent missing %` = pmis, `Born abroad %` = babr, `Birthplace missing %` = bmis)
stopifnot(identical(t5a$Country, old5a$Country), all(t5a$Cells == old5a$Cells), sum(t5a$N[t5a$Country != "Equal-country pooled"]) == 19063, all(t5a$`Born abroad %` == 0), all(t5a$`Birthplace missing %` == 0))
wr(t5a, "table_3_5a_respondents_native.csv")
cmp <- data.frame(Country = t5a$Country, N_native = t5a$N, N_full = old5a$N, num_native = t5a$`Numeracy mean`, num_full = old5a$`Numeracy mean`, lit_native = t5a$`Literacy mean`, lit_full = old5a$`Literacy mean`, aps_native = t5a$`APS mean`, aps_full = old5a$`APS mean`)
wr(cmp, "table_3_5a_native_vs_full.csv")

# ---- unchanged inputs: same cells and macro values (so Table 3.4, 3.5 panel B and the figures are not rebuilt) ---------------------------------------------------------------------------------
MAC <- c("ln_ptr", "ptr_level", "ln_births", "ln_gdp_b1", "edu_spend", "unemp_rate", "ptr_interp_share", "ptr_spliced_share", "n_ptr")
checks$macro_identical <- isTRUE(all.equal(as.data.frame(HCN %>% arrange(cell) %>% select(all_of(MAC))), as.data.frame(HCF %>% arrange(cell) %>% select(all_of(MAC))), tolerance = 0)); stopifnot(checks$macro_identical)
writeLines(c(sprintf("built %s", format(Sys.time())), sprintf("native headline: %d respondents, %d cells, %d countries", sum(HCN$n), nrow(HCN), n_distinct(HCN$iso3c)), sprintf("macro values of the 49 cells identical to the full-resident cells: %s", checks$macro_identical),
             capture.output(print(t2n))), file.path(OUTD, "build_log.txt"))
print(t2n); print(fl); cat("CH3 NATIVE TABLES DONE\n")
