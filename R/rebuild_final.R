# Render the main file, recompute the A8 dating sensitivities on the headline population (v6.34), run (or reuse) the cached bootstrap check, then render the appendix.
# Usage (from anywhere):  Rscript R/rebuild_final.R [--refresh-data] [--recompute-bootstrap] [--only=main|dating|bootstrap|appendix]
#   v6.34: the headline population (native-born) and the full-resident comparison are set inside the Rmd files and scripts (analysis/scripts/v6_34_sample.R); the stage "dating" runs
#           analysis/scripts/v6_34_dating_sensitivities.R (child sessions; reads the saved main state; writes outputs/appendix/a8_dating_sensitivities_native.csv), which the appendix reads.
#   (default)               everything validated is reused: the saved data files are checked against the rebuilt data and never overwritten; the Anderson-Rubin caches (PIAAC/cache/arpool_*, arjack_*) are reused when
#                           their inputs are unchanged; the 60 bootstraps of appendix A15 are reused when their input key is unchanged (otherwise recomputed, never silently reused).
#   --refresh-data          overwrite PIAAC/data/v6_cells.csv, PIAAC/data/v6_controls_provenance.csv and PIAAC/cache/v6_respondents.rds after the rebuild (V6_REFRESH_DATA=on).
#   --recompute-bootstrap   rerun the 60 wild cluster bootstraps and their draw-level validation (analysis/scripts/v6_33_wild_bootstrap_ar.R --recompute).
#   --only=...              run one stage only (the appendix needs the state saved by the main file).
# Output: analysis/thesis_main.html and analysis/thesis_appendix.html (ignored by git). Exports and document updates are done from the rendered reports and logs/results-<date>.csv (R/archive/ keeps the superseded export scripts).
args <- commandArgs(trailingOnly = TRUE)
PROJECT_ROOT <- Sys.getenv("THESIS_REPO", "C:/uni/PADOVA/Thesis/thesis-repo"); setwd(PROJECT_ROOT)
only <- sub("^--only=", "", grep("^--only=", args, value = TRUE)); stages <- if (length(only)) only else c("main", "dating", "bootstrap", "appendix")
Sys.setenv(V6_ARPOOL_CACHE = "on", V6_REFRESH_DATA = if ("--refresh-data" %in% args) "on" else "off")
if (file.exists("C:/Program Files/RStudio/resources/app/bin/quarto/bin/tools/pandoc.exe")) Sys.setenv(RSTUDIO_PANDOC = "C:/Program Files/RStudio/resources/app/bin/quarto/bin/tools")
stopifnot(rmarkdown::pandoc_available())
render <- function(nm) { cat("\nRENDER", nm, format(Sys.time()), "\n"); rmarkdown::render(file.path(PROJECT_ROOT, "analysis", paste0(nm, ".Rmd")), output_file = paste0(nm, ".html"), envir = globalenv(), quiet = FALSE); cat("RENDERED", nm, format(Sys.time()), "\n") }
if ("main" %in% stages) render("thesis_main")
if ("dating" %in% stages) { st <- system2(file.path(R.home("bin"), "Rscript.exe"), shQuote(file.path(PROJECT_ROOT, "analysis/scripts/v6_34_dating_sensitivities.R"))); if (st != 0) stop("dating stage failed (status ", st, ")") }
if ("bootstrap" %in% stages) { st <- system2(file.path(R.home("bin"), "Rscript.exe"), c(shQuote(file.path(PROJECT_ROOT, "analysis/scripts/v6_33_wild_bootstrap_ar.R")), if ("--recompute-bootstrap" %in% args) "--recompute")); if (st != 0) stop("bootstrap stage failed (status ", st, ")") }
if ("appendix" %in% stages) render("thesis_appendix")
cat("DONE:", paste(stages, collapse = ", "), "\n")
