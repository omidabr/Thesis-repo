# v6_34_sample.R (19 Oct 2026, v6.34 amendment, the project notes): the two Cycle 2 analysis populations and their fixed weights. Functions only: nothing runs when sourced.
# Needs the objects of v6_build.R in the calling (global) environment: RESP (the full eligible respondent cache, w_senate = full-eligible-resident normalisation), P, v6_cells(), dplyr.
#
#   "native"  respondents born in the survey country (A2_Q03A = 1). Headline since v6.34.
#             w_native = SPFWT0 / sum of SPFWT0 over all eligible native-born RESP records of the country (every available age band, also bands outside the estimation window).
#   "full"    the full resident sample (all birthplaces, including a missing birthplace). Headline v6.0 to v6.33; robustness comparison since v6.34.
#             w_full = SPFWT0 / sum of SPFWT0 over all eligible RESP records of the country (the v6.0 senate weight, unchanged).
# In each population the column w_senate is the weight of THAT population (so mk_data(), the cell weights and the displayed shares follow the selected sample); w_full and w_native keep both definitions
# explicitly (w_native is NA outside the native-born population; native denominators are never applied to other records). The denominators are computed once, on the eligible universe, and never on an
# estimation subsample or on an outcome's non-missing observations.
# Birthplace: A2_Q03A of PIAAC/data/step7_respondents.rds, joined on rowid = the row number of that file (assigned in v6_build.R before any filter; never recreated after filtering).
#   native = 1 (A2_Q03A = 1, born in the country), foreign = A2_Q03A = 2 (born abroad), unknown = any other value (missing or invalid). Unknown birthplace is not described as immigrant.

V634_VERSION <- "v6.34-1"
V634_POPS <- c(native = "Respondents born in the survey country (A2_Q03A = 1)", full = "Full resident sample (all birthplaces)")
V634_WEIGHT_RULE <- c(native = "SPFWT0 / sum of SPFWT0 over all eligible native-born respondent records of the country (all available age bands)",
                      full = "SPFWT0 / sum of SPFWT0 over all eligible respondent records of the country (all available age bands)")

# Birthplace of every row of step7_respondents.rds, with the identifiers used to check the row link.
v634_birthplace <- function() {
  s7 <- readRDS(file.path(P, "step7_respondents.rds"))
  dplyr::tibble(rowid = seq_len(nrow(s7)), bp_iso3c = as.character(s7$iso3c), bp_SPFWT0 = as.numeric(s7$SPFWT0), bp_PVNUM1 = as.numeric(s7$PVNUM1), A2_Q03A = as.numeric(s7$A2_Q03A),
                birthplace = dplyr::case_when(A2_Q03A == 1 ~ "native", A2_Q03A == 2 ~ "foreign", TRUE ~ "unknown"))
}

# Both populations from the full eligible respondent cache. Returns list(full = , native = , checks = ). Validates the row link (country, survey weight, first plausible value), uniqueness of rowid,
# that w_full reproduces the build's w_senate exactly, and that every weight is positive and finite.
v634_populations <- function(resp) {
  stopifnot("rowid must be unique in RESP" = !anyDuplicated(resp$rowid), "RESP must not already carry birthplace columns" = !any(c("birthplace", "w_full", "w_native") %in% names(resp)))
  bp <- v634_birthplace(); R <- dplyr::left_join(resp, bp, by = "rowid")
  link <- c(rows = nrow(R) == nrow(resp), iso3c = all(R$iso3c == R$bp_iso3c), SPFWT0 = isTRUE(all.equal(as.numeric(R$SPFWT0), R$bp_SPFWT0, tolerance = 0)),
            PVNUM1 = isTRUE(all.equal(as.numeric(R$PVNUM1), R$bp_PVNUM1, tolerance = 0)), no_dup = !anyDuplicated(R$rowid))
  if (!all(link)) stop("v634_populations: the rowid link to step7_respondents.rds fails: ", paste(names(link)[!link], collapse = ", "))
  R <- R %>% dplyr::select(-bp_iso3c, -bp_SPFWT0, -bp_PVNUM1)
  R$native <- ifelse(R$birthplace == "native", 1, ifelse(R$birthplace == "foreign", 0, NA_real_))           # the v6.18 coding of v619_native()
  R$w_full <- R$SPFWT0 / stats::ave(R$SPFWT0, R$iso3c, FUN = sum)
  stopifnot("w_full must reproduce the build's w_senate" = isTRUE(all.equal(R$w_full, resp$w_senate, tolerance = 1e-14)))
  nat <- R$birthplace == "native"; den <- tapply(R$SPFWT0[nat], R$iso3c[nat], sum)                         # fixed native denominators, computed once on the eligible universe (all bands)
  R$w_native <- ifelse(nat, R$SPFWT0 / unname(den[R$iso3c]), NA_real_)
  FULL <- R; FULL$w_senate <- FULL$w_full
  NATIVE <- R[nat, , drop = FALSE]; NATIVE$w_senate <- NATIVE$w_native
  stopifnot(all(is.finite(FULL$w_senate) & FULL$w_senate > 0), all(is.finite(NATIVE$w_senate) & NATIVE$w_senate > 0),
            all(abs(tapply(NATIVE$w_senate, NATIVE$iso3c, sum) - 1) < 1e-12), all(abs(tapply(FULL$w_senate, FULL$iso3c, sum) - 1) < 1e-12))
  list(full = FULL, native = NATIVE, denominators = den, checks = link)
}

# Set the global population objects that mk_data(), v6_cells() (default nresp) and the tables read: RESP, NRESP, CELLS, SAMPLE_ID. CELLS_V61 (the v6.1 window of appendix A6) is left as built
# by v6_build.R (full resident counts): it is a historical full-resident record and is not rebuilt on the native-born sample.
v634_use <- function(pop, pops = V634) {
  stopifnot(pop %in% names(V634_POPS))
  R <- pops[[pop]]; nr <- R %>% dplyr::count(iso3c, band, name = "n")
  assign("RESP", R, envir = globalenv()); assign("NRESP", nr, envir = globalenv())
  assign("CELLS", v6_cells(nresp = nr), envir = globalenv()); assign("SAMPLE_ID", pop, envir = globalenv())
  invisible(pop)
}

# Birthplace flow of the respondents of a set of cells (default: the full-resident headline cells), by country and in total.
v634_flow <- function(cells, pops = V634) {
  pops$full %>% dplyr::filter(cell %in% cells) %>% dplyr::group_by(iso3c) %>%
    dplyr::summarise(total = dplyr::n(), native = sum(birthplace == "native"), foreign = sum(birthplace == "foreign"), unknown = sum(birthplace == "unknown"), .groups = "drop")
}
