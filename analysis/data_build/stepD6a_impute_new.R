# stepD6a: multiple imputation of parental education (PAREDC2) for the countries added in D6 that were not in stepE5 (BEL EST FIN HRV HUN POL), same method as stepE5 (mice, PMM, 10 sets,
# predictors: country, female, 10-year age band, mean numeracy PV, mean literacy PV). Output PIAAC/data/stepD6a_pared_imputed.rds (rowid refers to step7_respondents.rds row numbers, as in stepE5).
suppressPackageStartupMessages({library(dplyr); library(mice)}); P <- file.path(Sys.getenv("PIAAC_DIR", "C:/uni/PADOVA/Thesis/PIAAC"), "data")
ctry <- c("BEL","EST","FIN","HRV","HUN","POL"); cl <- function(x) ifelse(x >= 6, NA, x)
r <- readRDS(file.path(P, "step7_respondents.rds")) %>% mutate(rowid = row_number()) %>% filter(iso3c %in% ctry, !is.na(SPFWT0), !is.na(PVNUM1))
r$female <- as.numeric(cl(r$GENDER_R) == 2); r$female[is.na(r$female)] <- 0; r$age10 <- ifelse(is.na(r$AGEG10LFS), 3, r$AGEG10LFS)
r$pvnum <- rowMeans(r[, paste0("PVNUM", 1:10)]); r$pvlit <- rowMeans(r[, paste0("PVLIT", 1:10)]); r$pared <- cl(r$PAREDC2)
d <- data.frame(pared = r$pared, country = factor(r$iso3c), female = r$female, age10 = r$age10, pvnum = r$pvnum, pvlit = r$pvlit)
cat("missing parental education:", sum(is.na(d$pared)), "of", nrow(d), "\n"); set.seed(20261002)
imp <- mice(d, m = 10, method = c("pmm", "", "", "", "", ""), maxit = 5, printFlag = FALSE)
out <- data.frame(rowid = r$rowid, iso3c = r$iso3c, pared_obs = r$pared); for (i in 1:10) out[[paste0("pared_imp", i)]] <- complete(imp, i)$pared
saveRDS(out, file.path(P, "stepD6a_pared_imputed.rds")); cat("NA left:", anyNA(out[, paste0("pared_imp", 1:10)]), "\n")
print(out %>% group_by(iso3c) %>% summarise(n = n(), missing = round(mean(is.na(pared_obs)), 3)) %>% as.data.frame())
