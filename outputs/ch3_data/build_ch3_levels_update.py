"""Rebuild the two Chapter 3 exhibits that depend on the PTR cell measure (v6.33: PTR in levels, arithmetic cell means).

Run from thesis-repo: python outputs/ch3_data/build_ch3_levels_update.py
Writes only: table_3_5b_cohort_series.csv/.md, table_3_5.md, ch3_fig3_detrended.png/.pdf, _detrended_patterns.csv.
Reads saved inputs only (no R, no model estimation); every other table and figure of build_ch3.py is left as it is.
"""
from __future__ import annotations

import pandas as pd

import build_ch3 as b


def main():
    hc = pd.read_csv(b.LOG/"v6_22_final_cells.csv")
    ann = pd.read_csv(b.LOG/"v6_21_c2_full_window_annual_coverage-20261010.csv")
    respondent = pd.read_csv(b.OUT/"_respondent_summary.csv")
    births = pd.read_csv(b.DATA/"step1_births_panel.csv")
    assert set(hc.iso3c) == set(b.ORDER) and len(hc) == 49 and int(hc.n.sum()) == 23641
    assert set(ann.iso3c) == set(b.ORDER) and len(ann) == 300
    hc = b.load_ptr_level(hc, ann)
    panel_a = b.make_panel_a(respondent, hc)
    panel_b = b.write_table_35(panel_a, hc, ann, births)
    b.write_detrended_patterns(b.fig_detrended(ann, hc))
    print(panel_b[["Country", "Cells", "ptr_mean", "ptr_min", "ptr_max"]].round(1).to_string(index=False))


if __name__ == "__main__":
    main()
