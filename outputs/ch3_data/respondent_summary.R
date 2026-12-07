# Descriptive extraction only. Reads saved respondent files; estimates no models.
root <- Sys.getenv("THESIS_REPO", "C:/uni/PADOVA/Thesis/thesis-repo")
data_root <- Sys.getenv("PIAAC_DIR", "C:/uni/PADOVA/Thesis/PIAAC")
out <- file.path(root, "outputs/ch3_data")
cells <- read.csv(file.path(root, "logs/v6_22_final_cells.csv"))
stopifnot(nrow(cells) == 49, sum(cells$n) == 23641)
resp <- readRDS(file.path(data_root, "cache/v6_respondents.rds"))
survey <- readRDS(file.path(data_root, "data/step7_respondents.rds"))
stopifnot(max(resp$rowid) <= nrow(survey))
all_resp <- resp
resp <- resp[resp$cell %in% cells$cell, , drop = FALSE]
stopifnot(nrow(resp) == 23641)
s <- survey[resp$rowid, , drop = FALSE]
wm <- function(x, w) { ok <- is.finite(x) & is.finite(w) & w > 0; if (!any(ok)) return(NA_real_); sum(x[ok] * w[ok]) / sum(w[ok]) }
wsd <- function(x, w) { ok <- is.finite(x) & is.finite(w) & w > 0; if (!any(ok)) return(NA_real_); mu <- wm(x[ok], w[ok]); sqrt(sum(w[ok] * (x[ok] - mu)^2) / sum(w[ok])) }
stats <- function(z, w) {
  p <- as.numeric(survey$PAREDC2[z$rowid]); b <- as.numeric(survey$A2_Q03A[z$rowid]);
  row <- data.frame(iso3c = if (length(unique(z$iso3c)) == 1) z$iso3c[1] else "ALL",
    respondents = nrow(z), cells = length(unique(z$cell)),
    female_pct = 100 * wm(z$female, w),
    parent_low_pct = 100 * wm(ifelse(p %in% 1:3, as.numeric(p == 1), NA), w),
    parent_upper_pct = 100 * wm(ifelse(p %in% 1:3, as.numeric(p == 2), NA), w),
    parent_tertiary_pct = 100 * wm(ifelse(p %in% 1:3, as.numeric(p == 3), NA), w),
    parent_missing_pct = 100 * wm(as.numeric(!(p %in% 1:3)), w),
    born_abroad_pct = 100 * wm(as.numeric(!is.na(b) & b == 2), w),
    birthplace_missing_pct = 100 * wm(as.numeric(!(b %in% 1:2)), w))
  for (domain in c("NUM", "LIT", "APS")) {
    means <- sds <- numeric(10)
    for (i in 1:10) { x <- z[[paste0("PV", domain, i)]]; means[i] <- wm(x, w); sds[i] <- wsd(x, w) }
    row[[paste0(tolower(domain), "_mean")]] <- mean(means)
    row[[paste0(tolower(domain), "_sd")]] <- mean(sds)
  }
  row
}
countries <- sort(unique(resp$iso3c))
rows <- lapply(countries, function(iso) { z <- resp[resp$iso3c == iso, , drop = FALSE]; stats(z, z$SPFWT0) })
# Equal country mass in the retained sample, for descriptive pooling only.
w_equal <- resp$SPFWT0 / ave(resp$SPFWT0, resp$iso3c, FUN = sum)
rows[[length(rows) + 1]] <- stats(resp, w_equal)
write.csv(do.call(rbind, rows), file.path(out, "_respondent_summary.csv"), row.names = FALSE)
# Counts needed for the age-resolution comparison; no row-level microdata are exported.
counts <- aggregate(rep(1L, nrow(all_resp)), list(iso3c = all_resp$iso3c, birth_year = all_resp$birth_year), sum)
names(counts)[3] <- "respondents"
write.csv(counts, file.path(out, "_annual_counts.csv"), row.names = FALSE)
eligible <- survey[!is.na(survey$SPFWT0) & !is.na(survey$PVNUM1) & survey$GENDER_R %in% 1:2, , drop = FALSE]
tab <- aggregate(rep(1L, nrow(eligible)), list(iso3c = eligible$iso3c, band10 = eligible$AGEG10LFS), sum)
names(tab)[3] <- "respondents"
write.csv(tab, file.path(out, "_tenyear_counts.csv"), row.names = FALSE)
