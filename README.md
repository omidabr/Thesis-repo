# Primary-School Pupil-Teacher Ratios and Adult Skills: Evidence from PIAAC in Europe

Code and results for my master's thesis in Applied Economics at the University of Padova (Department of Economics and Management "Marco Fanno", December 2026), supervised by Prof. Lorenzo Rocco.

**Author:** Omid Abolahrari

## Abstract

When births fall, school systems must decide whether to keep their teachers or cut posts, but little is known about the long-run effect of that choice on skills. This study asks whether the primary-school pupil-teacher ratio (PTR) that a birth cohort experienced affects its numeracy, literacy and adaptive problem solving skills in adulthood. It links 19,063 native-born adults aged 25–49, assessed in the OECD Survey of Adult Skills (PIAAC, 2022–23) in twelve European countries, to the national primary PTR of their five-year birth cohort. Because teacher numbers are not assigned to cohorts at random, the PTR is instrumented with cohort size, measured as departures of births from each country's linear trend. Larger cohorts faced more pupils per teacher (first-stage F = 25.4). The estimated effects on adult skills are negative, small and imprecise: one additional pupil per teacher changes numeracy by −0.018 standard deviations (95% confidence interval −0.078 to 0.042), with similar estimates for literacy and problem solving. Assigning school conditions to single birth years gives estimates two to four times more negative. Losses appear larger for adults from less advantaged families, though the differences are imprecise. Cohort size also predicts tertiary completion and the secondary-school PTR, so the effect of the primary PTR cannot be isolated. The results give limited support for expecting large average gains in adult skills from lower primary PTRs.

**Keywords:** pupil-teacher ratio, adult skills, PIAAC, cohort size, instrumental variables

## Design

- **Data:** PIAAC Cycle 2 public-use files (2022–23); births from UN World Population Prospects and Eurostat; primary PTR from UNESCO UIS and the World Bank WDI archive, with national statistics where those have gaps; GDP, education spending and unemployment controls (WDI, Penn World Table, Maddison, AMECO, Eurostat).
- **Sample:** 19,063 respondents born in the survey country, ages 25–49, in 49 country × five-year age-band cells across 12 countries (CZE, DEU, ESP, FIN, FRA, GBR, HUN, IRL, ITA, LTU, LVA, PRT).
- **Estimation:** 2SLS. The cell's mean primary PTR is instrumented with log births, with country fixed effects and country-specific trends. Estimates are pooled over the ten plausible values and the parental-education imputations (Rubin's rules), with standard errors clustered by cell.
- **Checks:** Anderson–Rubin sets, country clustering, a leave-one-country-out jackknife, wild cluster bootstrap tests, falsification and placebo cohorts, alternative dating rules, annual instead of five-year exposure, a pooled Cycle 1/Cycle 2 design, and heterogeneity by parental education.

## Main results

2SLS effect of one additional pupil per teacher, in PIAAC score points:

| Domain | Estimate | SE (cell) | 95% CI | Effect in SD |
|---|---|---|---|---|
| Numeracy | −0.98 | 1.67 | [−4.34, 2.37] | −0.018 |
| Literacy | −1.20 | 1.35 | [−3.91, 1.52] | −0.023 |
| Adaptive problem solving | −0.75 | 1.33 | [−3.41, 1.92] | −0.016 |

First stage: 9.34 pupils per teacher per unit of log births (SE 1.85), F = 25.4.

## Repository structure

```
R/rebuild_final.R           Runs the full pipeline (main report, dating checks, bootstrap, appendix)
analysis/
  thesis_main.Rmd           Main analysis: first stage, 2SLS, validity checks, heterogeneity
  thesis_appendix.Rmd       Appendix tables and robustness checks
  scripts/                  Sample construction, estimation helpers and supplementary analyses
  data_build/               Steps that build the cohort panel from the raw sources
outputs/                    Tables, figures and validation records read by the reports
logs/                       Three intermediate cell files used by the Chapter 3 tables
```

## Reproducing the results

1. Download the PIAAC Cycle 2 public-use files from the [OECD](https://www.oecd.org/en/about/programmes/piaac.html) into a local data folder (`<PIAAC_DIR>/data/Second/`). The microdata are not included in this repository.
2. Set two environment variables: `THESIS_REPO` (this repository) and `PIAAC_DIR` (the data folder).
3. Build the cohort panel by running the scripts in `analysis/data_build/` in order (`step1` → `step3`, `step7`, `stepD2` → `stepD6`, `stepE5`). They download the macro series and cache them under `PIAAC_DIR`.
4. From the repository root, run:

```bash
Rscript R/rebuild_final.R
```

Options: `--refresh-data`, `--recompute-bootstrap`, `--only=main|dating|bootstrap|appendix`. The reports are rendered to `analysis/thesis_main.html` and `analysis/thesis_appendix.html`.

Requirements: R 4.4+ with `fixest`, `dplyr`, `tidyr`, `haven`, `mice`, `WDI`, `readxl`, `jsonlite`, `zoo`, `ggplot2`, `gridExtra`, `tinytable`, `digest`, `dqrng`, `rmarkdown` and `knitr`. The bootstrap check also needs `fwildclusterboot` 0.14.0 and `summclust` 0.7.2, both archived on CRAN and installed from source. The Chapter 3 tables use Python 3 with `pandas`, `numpy` and `matplotlib`.
