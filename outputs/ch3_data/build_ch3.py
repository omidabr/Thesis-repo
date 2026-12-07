"""Build Chapter 3 descriptive exhibits from saved final inputs; no model estimation.

Run from thesis-repo: python outputs/ch3_data/build_ch3.py
The companion respondent_summary.R reads the saved RDS files using base R.
Table 3.5 panel B and Figure 3.1 use the PTR in levels (arithmetic cell mean, v6.33); build_ch3_levels_update.py rebuilds only those exhibits.
"""
from __future__ import annotations

import json
import math
import subprocess
import os
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = Path(__file__).resolve().parent
DATA = Path(os.environ.get("PIAAC_DIR", ROOT.parent / "PIAAC")) / "data"
PULL = DATA / "pulls"
LOG = ROOT / "logs"
ORDER = ["CZE", "DEU", "ESP", "FIN", "FRA", "GBR", "HUN", "IRL", "ITA", "LTU", "LVA", "PRT"]
NAME = dict(zip(ORDER, ["Czechia", "Germany", "Spain", "Finland", "France", "England", "Hungary", "Ireland", "Italy", "Lithuania", "Latvia", "Portugal"]))
MORE = {"AUT":"Austria","BEL":"Belgium (Flanders)","CHE":"Switzerland","DNK":"Denmark","EST":"Estonia","HRV":"Croatia","NLD":"Netherlands","NOR":"Norway","POL":"Poland","SVK":"Slovakia","SWE":"Sweden"}
ALL_NAME = NAME | MORE
SOURCE = {"CZE":"UIS", "DEU":"UIS unified Germany", "ESP":"UIS; accepted WDI archive", "FIN":"UIS; Finnish Statistical Yearbooks 1985–93", "FRA":"UIS; accepted WDI archive", "GBR":"England DfE to 2000; UK trend after", "HUN":"UIS", "IRL":"UIS; accepted WDI archive", "ITA":"UIS; accepted WDI archive", "LTU":"UIS", "LVA":"UIS", "PRT":"UIS; WDI archive; PORDATA/DGEEC 1989, 1996–99"}
FIELDWORK = {
"AUT":("1 Sep 2022","15 May 2023"),"BEL":("1 Sep 2022","18 Jun 2023"),"CHE":("5 Sep 2022","21 May 2023"),"CZE":("1 Sep 2022","2 Aug 2023"),"DEU":("1 Sep 2022","31 May 2023"),"DNK":("1 Sep 2022","16 Jun 2023"),"ESP":("8 Sep 2022","9 Jun 2023"),"EST":("12 Sep 2022","30 Apr 2023"),"FIN":("1 Sep 2022","15 Jun 2023"),"FRA":("6 Feb 2023","29 Apr 2023"),"GBR":("1 Sep 2022","5 Jun 2023"),"HRV":("15 Sep 2022","19 Jun 2023"),"HUN":("1 Sep 2022","15 Feb 2023"),"IRL":("26 Sep 2022","16 Jun 2023"),"ITA":("12 Sep 2022","2 Jul 2023"),"LTU":("16 Sep 2022","14 May 2023"),"LVA":("28 Oct 2022","16 Jun 2023"),"NLD":("5 Sep 2022","6 Aug 2023"),"NOR":("1 Sep 2022","30 Jun 2023"),"POL":("5 Sep 2022","30 Apr 2023"),"PRT":("21 Jan 2023","6 Aug 2023"),"SVK":("5 Sep 2022","11 Jun 2023"),"SWE":("3 Oct 2022","22 Jun 2023")}
FLOW = ["NLD", "AUT", "DNK", "NOR", "SWE", "CHE", "BEL", "HRV", "EST", "POL", "SVK"] + ORDER
WHY = {"NLD":"No public-use file", "AUT":"Ten-year age bands only", "DNK":"Ten-year age bands only", "NOR":"Ten-year age bands only", "SWE":"Ten-year age bands only", "CHE":"No usable historical PTR/school timing", "BEL":"Flanders sample; whole-Belgium PTR; fewer than 3 cells", "HRV":"PTR/control gaps; fewer than 3 cells", "EST":"PTR gaps; fewer than 3 cells", "POL":"PTR gaps; fewer than 3 cells", "SVK":"Birth-year-minus-one GDP gap; fewer than 3 cells"}
RES = {"AUT":"10-year bands","DNK":"10-year bands","NOR":"10-year bands","SWE":"10-year bands","FRA":"10-year bands, recovered","DEU":"5-year bands","HUN":"5-year bands","EST":"5-year bands","CHE":"5-year bands"}
for iso in ALL_NAME:
    RES.setdefault(iso, "Exact age")
RES["NLD"] = "No public file"

def fmt(x, n=1):
    return "—" if pd.isna(x) else f"{x:,.{n}f}"

def md_table(df, labels=None):
    """Markdown table in the thesis style: readable labels, comma thousands, one decimal for non-integers.
    Presentation only; the CSV files keep their own headers and values."""
    display = df.astype(object).where(pd.notna(df), "—")
    align = []
    for col in df.columns:
        if pd.api.types.is_float_dtype(df[col]):
            display[col] = [fmt(x, 1) for x in df[col]]
            align.append("right")
        elif pd.api.types.is_integer_dtype(df[col]) and not col.endswith("_year"):
            display[col] = [f"{x:,}" if pd.notna(x) else "—" for x in df[col]]
            align.append("right")
        else:
            display[col] = display[col].astype(str)
            align.append("left")
    if labels:
        display = display.rename(columns=labels)
    return display.to_markdown(index=False, disable_numparse=True, colalign=align)

def save_table(df, stem, caption, notes, labels=None, md_df=None):
    df.to_csv(OUT / f"{stem}.csv", index=False)
    text = f"{caption}\n\n" + md_table(df if md_df is None else md_df, labels) + f"\n\n**Notes.** {notes}\n"
    (OUT / f"{stem}.md").write_text(text, encoding="utf-8")

def fill_ptr():
    """Replicate the saved build's PTR source priority and <=4-year interpolation."""
    u = pd.read_csv(PULL / "ptr_uis_20062_20162.csv")[["iso3c","year","ptr_uis"]]
    ex = pd.read_csv(DATA / "stepD3_ptr_new.csv")
    out = []
    for iso in sorted(set(u.iso3c) | set(ex.iso3c)):
        x = pd.DataFrame({"year":range(1960, 2021)})
        x = x.merge(u[u.iso3c == iso], on="year", how="left")
        e = ex[ex.iso3c == iso].rename(columns={"val":"extra", "src":"extra_src"})
        x = x.merge(e[["year","extra","extra_src"]], on="year", how="left")
        ssb = x.extra_src.eq("SSB") & x.extra.notna()
        x.loc[ssb, "ptr_uis"] = x.loc[ssb, "extra"]
        x["ptr"] = x.ptr_uis.combine_first(x.extra)
        x["source"] = np.where(x.ptr_uis.notna(), "UIS", np.where(x.extra.notna(), x.extra_src, None))
        x.loc[ssb, "source"] = "SSB"
        observed_years = x.loc[x.ptr.notna(), "year"].to_numpy()
        observed_vals = x.loc[x.ptr.notna(), "ptr"].to_numpy()
        if len(observed_years) >= 2:
            for j in range(len(observed_years)-1):
                y0, y1 = observed_years[j:j+2]
                if 1 < y1-y0 <= 4:
                    gap = (x.year > y0) & (x.year < y1) & x.ptr.isna()
                    x.loc[gap, "ptr"] = np.interp(x.loc[gap,"year"], [y0,y1], observed_vals[j:j+2])
                    x.loc[gap, "source"] = "interpolated"
        if iso == "GBR":
            england = pd.read_csv(PULL / "ptr_england_dfe_bulletin12_00.csv")
            t = x.set_index("year")
            e0 = england.set_index("year").loc[2000,"ptr_england"]
            u0 = u[(u.iso3c=="GBR") & (u.year==2000)].ptr_uis.iloc[0]
            for year in range(1975,2011):
                ev = england.loc[england.year==year,"ptr_england"]
                if len(ev) and pd.notna(ev.iloc[0]):
                    t.loc[year,["ptr","source"]] = [float(ev.iloc[0]),"England DfE"]
                else:
                    uv = u[(u.iso3c=="GBR") & (u.year==year)].ptr_uis
                    if len(uv) and pd.notna(uv.iloc[0]):
                        t.loc[year,["ptr","source"]] = [float(e0*uv.iloc[0]/u0),"spliced"]
            x = t.reset_index()
        x["iso3c"] = iso
        out.append(x[["iso3c","year","ptr","source"]])
    return pd.concat(out, ignore_index=True)

def timing():
    entry = pd.DataFrame(json.loads((PULL/"v5_uis_entry.json").read_text(encoding="utf-8"))["records"])[["geoUnit","year","value"]]
    dur = pd.DataFrame(json.loads((PULL/"v5_uis_dur.json").read_text(encoding="utf-8"))["records"])[["geoUnit","year","value"]]
    rows = []
    for iso in ALL_NAME:
        e = dict(zip(entry.loc[entry.geoUnit==iso,"year"], entry.loc[entry.geoUnit==iso,"value"]))
        d = dict(zip(dur.loc[dur.geoUnit==iso,"year"], dur.loc[dur.geoUnit==iso,"value"]))
        if iso == "IRL": e[1997] = 5
        cand = sorted(set(float(a) for a in e.values() if pd.notna(a)))
        for b in range(1973,1998):
            valid = [a for a in cand if e.get(int(b+a+1)) == a]
            consistency = "ok" if len(valid)==1 else ("none" if not valid else "multiple")
            a = min(valid) if valid else e.get(b+7,np.nan)
            year = b+a+1 if pd.notna(a) else np.nan
            duration = d.get(int(year),np.nan) if pd.notna(year) else np.nan
            m = a+1+(duration-1)/2 if pd.notna(duration) else np.nan
            rows.append((iso,b,a,duration,m,consistency))
    return pd.DataFrame(rows,columns=["iso3c","birth_year","entry_age","duration","m","consistency"])

def tenyear_only_availability(tim, ptr, ten_n):
    """Descriptive final-window screen of the four ten-year-only files."""
    pwt=pd.read_csv(PULL/"gdp_pwt110_rgdpna_pop.csv")
    mad=pd.read_csv(PULL/"gdp_maddison_owid.csv")
    edu=pd.read_csv(PULL/"edu_uis_XGDP.FSGOV.csv").merge(pd.read_csv(PULL/"edu_eurostat_cofog_GF09.csv"),on=["iso3c","year"],how="outer")
    une=pd.read_csv(PULL/"unemp_wdi_SL.UEM.TOTL.NE.ZS.csv").merge(pd.read_csv(PULL/"unemp_ameco_ZUTN.csv"),on=["iso3c","year"],how="outer")
    def filled(g,primary,secondary=None):
        x=pd.DataFrame({"year":range(1960,2021)}).merge(g,on="year",how="left")
        v=x[primary].copy()
        if secondary: v=v.combine_first(x[secondary])
        years=x.loc[v.notna(),"year"].to_numpy()
        vals=v[v.notna()].to_numpy()
        for j in range(len(years)-1):
            if 1<years[j+1]-years[j]<=4:
                gap=(x.year>years[j])&(x.year<years[j+1])&v.isna()
                v.loc[gap]=np.interp(x.loc[gap,"year"],years[j:j+2],vals[j:j+2])
        return dict(zip(x.year,v))
    ptrmap=ptr.set_index(["iso3c","year"])["ptr"]
    result=[]
    for iso in ["AUT","DNK","NOR","SWE"]:
        gp=pwt[pwt.iso3c==iso].merge(mad[mad.iso3c==iso],on=["iso3c","year"],how="outer")
        overlap=gp[gp.gdp_pwt.notna()&gp.gdp_mad.notna()].sort_values("year")
        if len(overlap):
            ratio=overlap.gdp_pwt.iloc[0]/overlap.gdp_mad.iloc[0]
            gp["gdp_mad_sp"]=gp.gdp_mad*ratio
        else: gp["gdp_mad_sp"]=np.nan
        gd=filled(gp[["year","gdp_pwt","gdp_mad_sp"]],"gdp_pwt","gdp_mad_sp")
        ed=filled(edu[edu.iso3c==iso][["year","edu_uis","edu_es"]],"edu_uis","edu_es")
        un=filled(une[une.iso3c==iso][["year","unemp_wdi","unemp_ameco"]],"unemp_wdi","unemp_ameco")
        t=tim[tim.iso3c==iso]
        for band,lo,hi in [(3,1988,1997),(4,1978,1987)]:
            avail=[]
            for r in t[t.birth_year.between(lo,hi)].itertuples():
                if pd.isna(r.m):
                    avail.append((False,False,False,False));continue
                y1=int(r.birth_year+math.floor(r.m));y2=int(r.birth_year+math.ceil(r.m))
                pv=[ptrmap.get((iso,y),np.nan) for y in [y1,y2]]
                ev=[ed.get(y,np.nan) for y in [y1,y2]]
                uv=[un.get(y,np.nan) for y in [y1,y2]]
                avail.append((all(pd.notna(v) for v in pv),pd.notna(gd.get(r.birth_year-1,np.nan)),all(pd.notna(v) for v in ev),all(pd.notna(v) for v in uv)))
            n=ten_n[(ten_n.iso3c==iso)&(ten_n.band10==band)].respondents
            counts=np.array(avail,dtype=int).sum(axis=0)
            eligible=bool((counts>=6).all() and len(n) and n.iloc[0]>=30)
            result.append(dict(Country=MORE[iso],Age_group="25–34" if band==3 else "35–44",PTR_years=int(counts[0]),Prebirth_GDP_years=int(counts[1]),Spending_years=int(counts[2]),Unemployment_years=int(counts[3]),Respondents=int(n.iloc[0]) if len(n) else 0,Macro_complete=eligible))
    return pd.DataFrame(result)

LAB_A={"Numeracy mean":"Numeracy mean","APS mean":"Adaptive problem solving mean","APS SD":"Adaptive problem solving SD","Female %":"Female (%)","Parent below upper sec %":"Parent below upper secondary (%)","Parent upper sec %":"Parent upper secondary (%)","Parent tertiary %":"Parent tertiary (%)","Parent missing %":"Parent missing (%)","Born abroad %":"Born abroad (%)","Birthplace missing %":"Birthplace missing (%)"}
LAB_B5={"births_thousands":"Births (thousands)","ptr":"PTR (pupils per teacher)","education_spending_pct":"Education spending (% of GDP)","unemployment_pct":"Unemployment (%)","gdp_pc_thousands":"GDP per capita (thousands of 2021 US dollars)"}

def load_ptr_level(hc, ann):
    """Add ptr_level: the arithmetic mean of the annual mid-primary PTR over each cell's cohorts, in pupils per teacher
    (the treatment of the v6.33 specification). logs/v6_22_final_cells.csv holds only ln_ptr, the mean of the annual logs,
    so ptr_level comes from the saved cell file (in_sample rows). Checks: same 49 cells and ln_ptr, and ptr_level equals
    the mean of exp(ln_ptr) over the cell's annual cohorts."""
    cells = pd.read_csv(DATA/"v6_cells.csv")
    cells = cells[cells.in_sample][["iso3c","band","ln_ptr","ptr_level"]].rename(columns={"ln_ptr":"ln_ptr_cells"})
    out = hc.merge(cells, on=["iso3c","band"], how="left", validate="one_to_one")
    assert len(cells)==49 and len(out)==49 and out.ptr_level.notna().all()
    assert np.nanmax(np.abs(out.ln_ptr-out.ln_ptr_cells)) < 1e-8
    am = ann.assign(ptr_a=np.exp(ann.ln_ptr)).groupby(["iso3c","band"]).ptr_a.mean().rename("am").reset_index()
    chk = out.merge(am, on=["iso3c","band"])
    assert len(chk)==49 and np.abs(chk.ptr_level-chk.am).max() < 1e-8
    return out.drop(columns="ln_ptr_cells")

def make_panel_a(respondent, hc):
    panel_a=respondent.copy()
    panel_a["Country"]=panel_a.iso3c.map(NAME).fillna("Equal-country pooled")
    panel_a["Nominal_birth_years"]=panel_a.iso3c.map(lambda i: f"{int(2022-hc.loc[hc.iso3c==i,'age_hi'].max())}–{int(2022-hc.loc[hc.iso3c==i,'age_lo'].min())}" if i in ORDER else "1973–1997")
    panel_a=panel_a[["Country","respondents","cells","Nominal_birth_years","num_mean","num_sd","lit_mean","lit_sd","aps_mean","aps_sd","female_pct","parent_low_pct","parent_upper_pct","parent_tertiary_pct","parent_missing_pct","born_abroad_pct","birthplace_missing_pct"]]
    panel_a.columns=["Country","N","Cells","Nominal birth years","Numeracy mean","Numeracy SD","Literacy mean","Literacy SD","APS mean","APS SD","Female %","Parent below upper sec %","Parent upper sec %","Parent tertiary %","Parent missing %","Born abroad %","Birthplace missing %"]
    return panel_a

def write_table_35(panel_a, hc, ann, births):
    """Table 3.5 panel B (CSV and MD) and the combined table_3_5.md. hc must carry ptr_level (load_ptr_level)."""
    b= births.rename(columns={"year":"birth_year"})[["iso3c","birth_year","births_wpp"]]
    annb=ann.merge(b,on=["iso3c","birth_year"],how="left")
    raw=[]
    for _,cell in hc.iterrows():
        g=annb[(annb.iso3c==cell.iso3c)&(annb.band==cell.band)]
        raw.append(dict(iso3c=cell.iso3c, births_thousands=g.births_wpp.mean()/1000, ptr=cell.ptr_level, education_spending_pct=cell.edu_spend, unemployment_pct=cell.unemp_rate, gdp_pc_thousands=math.exp(cell.ln_gdp_b1)/1000))
    raw=pd.DataFrame(raw)
    cols=["births_thousands","ptr","education_spending_pct","unemployment_pct","gdp_pc_thousands"]
    pb=[]
    for iso,g in list(raw.groupby("iso3c",sort=False))+[("ALL",raw)]:
        row={"Country":NAME.get(iso,"Equal-country pooled"),"Cells":len(g)}
        for col in cols:
            row[col+"_mean"]=g[col].mean() if iso!="ALL" else raw.groupby("iso3c")[col].mean().mean()
            row[col+"_min"]=g[col].min(); row[col+"_max"]=g[col].max()
        pb.append(row)
    panel_b=pd.DataFrame(pb)
    panel_b["_order"]=panel_b.Country.map({NAME[i]:j for j,i in enumerate(ORDER)}).fillna(99)
    panel_b=panel_b.sort_values("_order").drop(columns="_order")
    notes5b="One observation per retained country × five-year age-band cell. The mean is the arithmetic mean across a country's cells; min and max are cell extremes. Births are arithmetic annual live-birth counts in thousands averaged over each cell's five cohorts (UN WPP 2024). The England row uses United Kingdom births but England PTR and respondents. PTR is in pupils per teacher and is the arithmetic mean of the annual mid-primary PTR over the cohorts of each cell, the cell measure of the main specification; the geometric mean, exp(mean annual log PTR), is the robustness measure (Appendix A14). GDP per capita is exp(mean annual log level) in each cell, hence a geometric mean. Government education spending on all levels and unemployment are percentages, each averaged over available years under the 60% rule. GDP per capita is PWT 11.0 rgdpna/pop (Maddison-spliced where needed), in thousands of constant-2021 US dollars per person, dated at birth year minus one; PTR, spending and unemployment are dated at mid-primary. The pooled mean first averages cells within country, then countries equally; pooled min/max span all 49 cells. No estimation weights are applied to macro-cell summaries."
    LAB_B={k+suf:v+lab for k,v in LAB_B5.items() for suf,lab in [("_mean",", mean"),("_min",", minimum"),("_max",", maximum")]}
    save_table(panel_b,"table_3_5b_cohort_series","Table 3.5, panel B. Cohort-cell series",notes5b,labels=LAB_B)
    compact_s=panel_a[["Country","Numeracy mean","Numeracy SD","Literacy mean","Literacy SD","APS mean","APS SD"]].copy()
    compact_a=panel_a[["Country","N","Cells","Nominal birth years","Female %","Parent below upper sec %","Parent upper sec %","Parent tertiary %","Parent missing %","Born abroad %","Birthplace missing %"]].copy()
    compact_b=panel_b[["Country","Cells"]].copy()
    for key,label in LAB_B5.items():
        compact_b[label]=panel_b.apply(lambda r:f"{r[key+'_mean']:,.1f} ({r[key+'_min']:,.1f}–{r[key+'_max']:,.1f})",axis=1)
    cap5="Table 3.5. Respondent characteristics and cohort-series levels by country in the final estimation sample."
    notesA=(OUT/"table_3_5a_respondents.md").read_text(encoding="utf-8").split("**Notes.** ",1)[1].rstrip("\n")
    body="\n\n".join([cap5,"Panel A. Respondents: scores",md_table(compact_s,LAB_A),"Panel A. Respondents: composition and parental education",md_table(compact_a,LAB_A),"Panel B. Cohort-cell series: mean (minimum–maximum)",md_table(compact_b),"**Panel A notes.** "+notesA+" APS = adaptive problem solving.","**Panel B notes.** "+notes5b])
    (OUT/"table_3_5.md").write_text(body+"\n",encoding="utf-8")
    return panel_b

# Common figure style: gray only, legible in print.
def set_figure_style():
    plt.rcParams.update({"font.family":"DejaVu Sans","font.size":9,"axes.spines.top":False,"axes.spines.right":False,"savefig.facecolor":"white"})

def panels(kind, ylabel):
    """No title inside the image: the caption comes from LaTeX, below the figure."""
    fig,axes=plt.subplots(4,3,figsize=(12.4,11.8),sharex=True)
    for ax,iso in zip(axes.flat,ORDER):
        ax.set_title(NAME[iso],fontsize=10,fontweight="bold",loc="left")
        ax.grid(axis="y",color=".87",linewidth=.5)
    fig.supxlabel("School-year label" if kind=="sources" else "Birth year",fontsize=10,y=.065)
    fig.supylabel(ylabel,fontsize=10)
    return fig,axes

def export(fig, stem, rect=(.035,.11,1,1)):
    fig.tight_layout(rect=rect,pad=1.2)
    fig.savefig(OUT/f"{stem}.png",dpi=300)
    fig.savefig(OUT/f"{stem}.pdf")
    plt.close(fig)

def _tick_step(maxabs):
    """Smallest round step s with 2s >= 1.06 * maxabs: each y axis runs from -2s to 2s, zero at the centre."""
    need=maxabs*1.06/2
    e=10**math.floor(math.log10(need))
    for k in (1,1.5,2,2.5,3,4,5,6,8,10):
        if k*e>=need-1e-12: return k*e

def _tick_labels(vals):
    for d in range(4):
        if all(abs(v-round(v,d))<1e-9 for v in vals): break
    return [f"{v:.{d}f}".replace("-","−") for v in vals]

def fig_detrended(ann, hc):
    """Figure 3.1: annual log births (left axis, log points) and annual PTR in pupils per teacher (right axis), each as a
    deviation from its own country linear trend fitted on the retained cohort years. PTR annual level = exp(ln_ptr);
    thick segments = five-year cell value (log births; ptr_level, the arithmetic cell mean) minus the fitted trend at the
    cell mid-birth year. Each panel's two axes are scaled separately and share the zero line.
    Returns one row per country for the pattern file."""
    set_figure_style()
    fig,axes=panels("detrended","Log births: deviation from country linear trend (log points)")
    fig.text(.985,.5,"PTR: deviation from country linear trend (pupils per teacher)",rotation=270,ha="center",va="center",fontsize=10,color=".3")
    patterns=[]
    for ax,iso in zip(axes.flat,ORDER):
        g=ann[ann.iso3c==iso].merge(hc[["iso3c","band"]],on=["iso3c","band"]).sort_values("birth_year").copy()
        g["ptr_lv"]=np.exp(g.ln_ptr)
        vb=g.ln_births.notna(); vp=g.ln_ptr.notna()
        fb=np.polyfit(g.birth_year[vb],g.ln_births[vb],1)
        fp=np.polyfit(g.birth_year[vp],g.ptr_lv[vp],1)
        fl=np.polyfit(g.birth_year[vp],g.ln_ptr[vp],1)      # log PTR trend: only for the pattern file
        g["b_res"]=g.ln_births-np.polyval(fb,g.birth_year)
        g["p_res"]=g.ptr_lv-np.polyval(fp,g.birth_year)
        g["l_res"]=g.ln_ptr-np.polyval(fl,g.birth_year)
        segs=[]
        for band,bandg in g.groupby("band"):
            cell=hc[(hc.iso3c==iso)&(hc.band==band)].iloc[0]
            lo,hi=bandg.birth_year.min()-.4,bandg.birth_year.max()+.4
            segs.append((cell.ln_births-np.polyval(fb,cell.mid_birth_year),cell.ptr_level-np.polyval(fp,cell.mid_birth_year),lo,hi))
        ax2=ax.twinx()                                        # right axis: PTR; births drawn on top
        ax.set_zorder(ax2.get_zorder()+1); ax.patch.set_visible(False)
        ax.grid(False); ax2.grid(axis="y",color=".87",linewidth=.5)
        ax2.axhline(0,color=".6",lw=.7)
        ax.plot(g.birth_year,g.b_res,ls="-",marker="o",markersize=2.5,color=".15",lw=1.05)
        ax2.plot(g.birth_year,g.p_res,ls="--",marker="s",markersize=2.5,color=".53",lw=1.05)
        for vb_,vp_,lo,hi in segs:
            ax.hlines(vb_,lo,hi,color=".1",lw=2.5,linestyles="-")
            ax2.hlines(vp_,lo,hi,color=".5",lw=2.5,linestyles="--")
        sb=_tick_step(max(g.b_res.abs().max(),max(abs(s[0]) for s in segs)))
        sp=_tick_step(max(g.p_res.abs().max(),max(abs(s[1]) for s in segs)))
        for a,s in ((ax,sb),(ax2,sp)):
            ticks=np.arange(-2,3)*s
            a.set_ylim(-2*s,2*s); a.set_yticks(ticks); a.set_yticklabels(_tick_labels(ticks))
        ax2.spines["right"].set_visible(True); ax2.spines["right"].set_color(".45")
        ax2.tick_params(axis="y",colors=".35")
        ax.set_xlim(1972.5,1997.5)
        ax.set_xticks([1973,1983,1993,1997]);ax.tick_params(axis="x",labelrotation=35)
        patterns.append((iso,len(g),int(vp.sum()),float(g[["b_res","l_res"]].corr().iloc[0,1]),float(g[["b_res","p_res"]].corr().iloc[0,1])))
    fig.legend(handles=[Line2D([0],[0],color=".15",marker="o",markersize=3,label="Log births (cohort b)"),Line2D([0],[0],color=".53",ls="--",marker="s",markersize=3,label="PTR (mid-primary year b + m)"),Line2D([0],[0],color=".2",lw=3,label="Five-year cell value")],loc="lower center",ncol=3,bbox_to_anchor=(.5,.01),frameon=False)
    export(fig,"ch3_fig3_detrended",rect=(.035,.11,.965,1))
    return patterns

def write_detrended_patterns(rows):
    pd.DataFrame(rows,columns=["iso3c","retained_cohort_years","cohort_years_with_ptr","correlation_of_separately_detrended_annual_logs","correlation_detrended_log_births_and_ptr_levels"]).to_csv(OUT/"_detrended_patterns.csv",index=False)

def main():
    subprocess.run(["Rscript", str(OUT/"respondent_summary.R")], check=True, cwd=ROOT)
    hc = pd.read_csv(LOG/"v6_22_final_cells.csv")
    candidate = pd.read_csv(DATA/"v6_cells.csv")
    ann = pd.read_csv(LOG/"v6_21_c2_full_window_annual_coverage-20261010.csv")
    respondent = pd.read_csv(OUT/"_respondent_summary.csv")
    births = pd.read_csv(DATA/"step1_births_panel.csv")
    annual_n = pd.read_csv(OUT/"_annual_counts.csv")
    ten_n = pd.read_csv(OUT/"_tenyear_counts.csv")
    ptr = fill_ptr()
    tim = timing()
    ptr_at=ptr.set_index(["iso3c","year"])["ptr"]
    for r in ann.itertuples():
        if pd.isna(r.ln_ptr): continue
        y1=int(r.birth_year+math.floor(r.m)); y2=int(r.birth_year+math.ceil(r.m))
        v=(ptr_at.get((r.iso3c,y1),np.nan)+ptr_at.get((r.iso3c,y2),np.nan))/2
        assert abs(math.log(v)-r.ln_ptr)<1e-8, (r.iso3c,r.birth_year,v,r.ln_ptr)
    assert set(hc.iso3c)==set(ORDER) and len(hc)==49 and int(hc.n.sum())==23641
    assert set(ann.iso3c)==set(ORDER) and len(ann)==300 and ann.birth_year.min()==1973 and ann.birth_year.max()==1997
    assert respondent.loc[respondent.iso3c=="ALL","respondents"].iloc[0]==23641
    for col in ["ln_births","ln_ptr","ln_gdp_b1","edu_spend","unemp_rate"]:
        c = ann.groupby(["iso3c","band"])[col].mean().rename("v").reset_index()
        chk = hc[["iso3c","band",col]].merge(c,on=["iso3c","band"])
        assert np.nanmax(np.abs(chk[col]-chk.v)) < 1e-8, col
    hc=load_ptr_level(hc,ann)   # adds ptr_level: arithmetic cell mean of the annual PTR (pupils per teacher)

    # 3.1: one common denominator, the observed midpoint school-year inputs.
    src = hc.groupby("iso3c",sort=False).agg(cells=("band","size"),respondents=("n","sum"),ptr_inputs=("n_ptr","sum"),observed=("n_ptr_obs","sum"),spliced=("n_ptr_spliced","sum"),interpolated=("n_ptr_interp","sum"))
    src["filled_cells"] = hc.assign(filled=(hc.n_ptr_spliced+hc.n_ptr_interp)>0).groupby("iso3c").filled.sum()
    src = src.reindex(ORDER)
    pooled = src.sum(numeric_only=True)
    shares = 100*pooled[["observed","spliced","interpolated"]]/pooled.ptr_inputs
    assert all(abs(shares[k]-v)<0.06 for k,v in {"observed":88.6,"spliced":8.1,"interpolated":3.3}.items()), shares.to_dict()
    t1=[]
    for iso,row in src.iterrows():
        t1.append(dict(Country=NAME[iso], PTR_source_and_territory=SOURCE[iso], Cells=int(row.cells), Respondents=int(row.respondents), PTR_inputs=int(row.ptr_inputs), Observed_pct=100*row.observed/row.ptr_inputs, Spliced_pct=100*row.spliced/row.ptr_inputs, Interpolated_pct=100*row.interpolated/row.ptr_inputs, Cells_with_fill=int(row.filled_cells)))
    t1.append(dict(Country="Total",PTR_source_and_territory="Pooled headline cells",Cells=49,Respondents=23641,PTR_inputs=int(pooled.ptr_inputs),Observed_pct=shares.observed,Spliced_pct=shares.spliced,Interpolated_pct=shares.interpolated,Cells_with_fill=int(pooled.filled_cells)))
    t1=pd.DataFrame(t1)
    save_table(t1,"table_3_1","Table 3.1. Sources of the primary pupil–teacher ratio and shares of observed, spliced and interpolated annual cohort inputs in the final sample.","The denominator of all source shares is the number of available annual cohort PTR inputs in the retained five-year cells (241 pooled); half-year midpoints contribute half to each school-year input. Observed includes UIS, accepted WDI archive and England DfE values. Spliced values are rescaled national or UK-trend series; interpolated values bridge observed endpoints at most four years apart. Cells with fill have at least one spliced or interpolated cohort input. N is unweighted respondents. England is the sampled PTR territory; UK births are national.",labels={"PTR_source_and_territory":"PTR source and territory","Observed_pct":"Observed (%)","Spliced_pct":"Spliced (%)","Interpolated_pct":"Interpolated (%)","PTR_inputs":"Annual PTR inputs","Cells_with_fill":"Cells with filled values"})

    # 3.2: comparable resolution calculations for the 12 retained countries.
    a = ann.merge(annual_n,on=["iso3c","birth_year"],how="left")
    annual_ok = a.birth_year.between(1973,1997) & a[["ln_births","ln_ptr","ln_gdp_b1","edu_spend","unemp_rate"]].notna().all(axis=1) & a.respondents.ge(30)
    annual = a[annual_ok & a.iso3c.isin([i for i in ORDER if i not in ("DEU","HUN")])]
    annual_ct = annual.groupby("iso3c").agg(cells=("birth_year","size"),respondents=("respondents","sum"))
    annual_ct = annual_ct[annual_ct.cells>=3]
    # A ten-year public band must be entirely inside 25–49: only 25–34 and 35–44.
    ann10 = ann.copy()
    ann10["band10"] = np.select([ann10.birth_year.between(1988,1997),ann10.birth_year.between(1978,1987)],[3,4],default=0)
    ten_cells=[]
    for (iso,b),g in ann10[ann10.band10.isin([3,4])].groupby(["iso3c","band10"]):
        shares10=g[["ln_births","ln_ptr","ln_gdp_b1","edu_spend","unemp_rate"]].notna().mean()
        n=ten_n[(ten_n.iso3c==iso)&(ten_n.band10==b)].respondents
        if (shares10>=.6).all() and len(n) and n.iloc[0]>=30:
            ten_cells.append((iso,b,int(n.iloc[0])))
    ten_cells=pd.DataFrame(ten_cells,columns=["iso3c","band10","respondents"])
    ten_ct=ten_cells.groupby("iso3c").agg(cells=("band10","size"),respondents=("respondents","sum"))
    ten_extra=tenyear_only_availability(tim,ptr,ten_n)
    ten_extra.to_csv(OUT/"_tenyear_only_availability.csv",index=False)
    ten_extra_summary="; ".join(f"{country} {int(g.Macro_complete.sum())}/2" for country,g in ten_extra.groupby("Country",sort=False))
    five_ct=hc.groupby("iso3c").agg(cells=("band","size"),respondents=("n","sum"))
    t2=[]
    for lab,ct in [("Annual birth year",annual_ct),("Five-year bands (headline)",five_ct),("Ten-year bands",ten_ct)]:
        t2.append(dict(Resolution=lab,Countries=len(ct),Respondents=int(ct.respondents.sum()),Cells=int(ct.cells.sum()),Cells_per_country=f"{ct.cells.min()}–{ct.cells.max()}",Cells_after_country_FE_and_trends=int((ct.cells-2).clip(lower=0).sum()),Country_scope="Retained 12-country universe; exact-birth-year countries only" if lab.startswith("Annual") else "Retained 12-country universe",Additional_tenyear_only_files=ten_extra_summary if lab.startswith("Ten-year") else "—"))
    save_table(pd.DataFrame(t2),"table_3_2","Table 3.2. The number of available cohort cells at annual, five-year and ten-year age resolution under the final birth-window and variable-coverage rules.","Comparable descriptive calculation over the final 12-country universe, ages 25–49 and nominal cohorts 1973–1997. Annual cells require a known birth year, all headline variables and at least 30 respondents. Five-year cells are the saved headline sample and require at least 60% annual coverage for each variable, at least 30 respondents and at least three cells per country. Ten-year cells use only the complete public groups ages 25–34 and 35–44, apply the same 60% variable rule and at least 30 respondents, and have at most two cells per country. The last column subtracts two cells per country for country effects and linear trends, floored at zero; it is a count, not a model estimate. The additional-file column gives macro-complete ten-year cells out of two for Austria, Denmark, Norway and Sweden, screened from the same saved UIS, GDP, spending, unemployment and PTR source files; they are not included in the comparable 12-country totals. Exact component-year counts and respondent counts are in `_tenyear_only_availability.csv`. The annual row counts every annual cell with all headline variables in the ten countries with a known birth year, so it is not the common sample of 20,693 respondents used to compare annual and five-year first stages in Section 5.1 and Appendix A2. No first stage or other model is estimated.",labels={"Cells_per_country":"Cells per country","Cells_after_country_FE_and_trends":"Cells after country effects and trends","Country_scope":"Country scope","Additional_tenyear_only_files":"Macro-complete ten-year cells in the four ten-year-only files (of 2 each)"})

    # 3.3: each country appears exactly once in the exclusion sequence.
    ptr_lookup=ptr.set_index(["iso3c","year"])["ptr"]
    date_range={}
    for iso,g in tim.groupby("iso3c"):
        years=[]
        for _,r in g.iterrows():
            if pd.isna(r.m): continue
            ys=[int(r.birth_year+math.floor(r.m)),int(r.birth_year+math.ceil(r.m))]
            if all(pd.notna(ptr_lookup.get((iso,y),np.nan)) for y in ys): years.extend(ys)
        date_range[iso]=(min(years),max(years)) if years else (np.nan,np.nan)
    c_final=candidate.groupby("iso3c").apply(lambda x: pd.Series({"cells":int(x.headline.sum()),"respondents":int(x.loc[x.headline,"n"].sum())}),include_groups=False)
    t3=[]
    for iso in FLOW:
        if iso in ORDER:
            q=hc[hc.iso3c==iso]; cells=int(len(q)); n=int(q.n.sum()); status="Retained"
            why="Meets cell rule"
        else:
            cells=int(c_final.loc[iso,"cells"]) if iso in c_final.index else 0
            n=int(c_final.loc[iso,"respondents"]) if iso in c_final.index else 0
            status="Excluded"; why=WHY[iso]
        lo,hi=date_range.get(iso,(np.nan,np.nan))
        d=FIELDWORK[iso]
        birth="2022 − exact age" if RES[iso]=="Exact age" else ("Event year–age pairs" if iso=="FRA" else ("—" if iso=="NLD" else "Age band only"))
        t3.append(dict(Country=ALL_NAME[iso],Fieldwork_start=d[0],Fieldwork_end=d[1],Public_age=RES[iso],Birth_year_derivation=birth,First_PTR_midyear=lo,Last_PTR_midyear=hi,Macro_complete_cells=cells,Respondents_in_those_cells=n,Status=status,Primary_reason=why))
    t3=pd.DataFrame(t3)
    for col in ["First_PTR_midyear","Last_PTR_midyear"]: t3[col]=t3[col].astype("Int64")
    assert len(t3)==23 and (t3.Status=="Retained").sum()==12 and int(t3.loc[t3.Status=="Retained","Macro_complete_cells"].sum())==49 and int(t3.loc[t3.Status=="Retained","Respondents_in_those_cells"].sum())==23641
    missed=[]
    vlabel={"ln_ptr_share":"PTR","ln_gdp_b1_share":"pre-birth GDP","edu_spend_share":"spending","unemp_rate_share":"unemployment"}
    for _,r in candidate[candidate.iso3c.isin(["CZE","DEU","ESP","HUN","LTU","LVA"]) & candidate.band.isin([6,7]) & ~candidate.headline].sort_values(["iso3c","band"],ascending=[True,False]).iterrows():
        fail=[v for k,v in vlabel.items() if pd.isna(r[k]) or r[k]<.6]
        if fail: missed.append(f"{r.iso3c} {2022-int(r.age_hi)}–{2022-int(r.age_lo)}: {', '.join(fail)}")
    notes3="The 23 European participants progress to 22 public-use files after the Netherlands, 18 after four ten-year-only files, 17 after Switzerland and 12 after Belgium, Croatia, Estonia, Poland and Slovakia. Greece did not participate in Cycle 2. Fieldwork dates: OECD (2025), Survey of Adult Skills 2023 Technical Report, Table 17.1, p. 392; Belgium dates refer to the Flemish Region and England to England (UK). PTR endpoints are the earliest/latest available midpoint school-year labels among nominal cohorts 1973–1997, from the saved source series and UIS timing, regardless of final cell retention. Blank endpoints mean no cohort with both midpoint years available. Macro-complete cells require the 60% rule, all headline controls and at least 30 respondents; excluded-country cells shown are pre three-cell country gate. The final sample has 49 cells and 23,641 unweighted respondents. Each country is excluded once. For older cells lost by retained countries, the variables below fail the 60% availability rule: "+"; ".join(missed)+"."
    md3=t3.copy()
    md3["First / last PTR mid-year"]=[f"{a} / {b}" if pd.notna(a) and pd.notna(b) else "—" for a,b in zip(t3.First_PTR_midyear,t3.Last_PTR_midyear)]
    md3=md3.drop(columns=["First_PTR_midyear","Last_PTR_midyear"])
    md3=md3[["Country","Fieldwork_start","Fieldwork_end","Public_age","Birth_year_derivation","First / last PTR mid-year","Macro_complete_cells","Respondents_in_those_cells","Status","Primary_reason"]]
    save_table(t3,"table_3_3","Table 3.3. From 23 European PIAAC Cycle 2 participants to the twelve-country estimation sample.",notes3,md_df=md3,labels={"Fieldwork_start":"Fieldwork start","Fieldwork_end":"Fieldwork end","Public_age":"Age in public file","Birth_year_derivation":"How the birth year is obtained","Macro_complete_cells":"Cells with every series","Respondents_in_those_cells":"Respondents in those cells","Primary_reason":"Main reason"})

    # 3.4: saved cohort timing, same definitions as rendered Table 1b.
    rows=[]
    def range_text(z):
        v=sorted(set(round(float(x),1) for x in z.dropna()))
        return "—" if not v else (f"{v[0]:g}" if len(v)==1 else f"{v[0]:g}–{v[-1]:g}")
    for iso in ORDER:
        g=ann[ann.iso3c==iso]
        rows.append(dict(Country=NAME[iso],Entry_age=range_text(g.entry_age),Primary_duration_years=range_text(g.duration),Midprimary_m_years_after_birth=range_text(g.m),Fallback_entry_age_cohorts=int(g.consistency.ne("ok").sum()),Nominal_cohorts=len(g)))
    save_table(pd.DataFrame(rows),"table_3_4","Table 3.4. Official primary entry age, duration and cohort-specific mid-primary timing in the twelve sample countries, nominal birth cohorts 1973–1997.","Nominal cohorts 1973–1997 under the common 2022 reference. Entry age a and duration d are UIS school-structure series in the cohort's starting school-year label; m = a + 1 + (d − 1)/2. A half-year m averages the two adjacent school years in levels before logging PTR. Fallback means no unique self-consistent entry age; the age at the age-six anchor is used. These are official structure proxies, not observed individual school histories. Source: saved final annual cohort panel and Table 1b of the rendered main report.",labels={"Entry_age":"Entry age","Primary_duration_years":"Primary duration (years)","Midprimary_m_years_after_birth":"Mid-primary point m (years after birth)","Fallback_entry_age_cohorts":"Cohorts with fallback entry age","Nominal_cohorts":"Nominal cohorts"})

    # 3.5A: scores calculated separately across 10 plausible values in R, then averaged.
    panel_a=make_panel_a(respondent,hc)
    save_table(panel_a,"table_3_5a_respondents","Table 3.5, panel A. Respondent characteristics and skills","Headline sample. N and cells are unweighted counts; all percentages and score moments use PIAAC SPFWT0 weights within each country. Observed parental-education shares use valid PAREDC2 values 1–3 as their denominator; missing share uses all respondents. Born abroad uses country-of-birth code A2_Q03A = 2 among all respondents; missing is invalid/absent A2_Q03A. Each score mean and weighted SD is calculated separately for ten plausible values and the ten statistics are averaged. The pooled row assigns equal total weight to each country within the retained sample for descriptive purposes; it is not the fixed full-eligible-population senate weight used in the regressions. Scores use the PIAAC 0–500 scale.",labels=LAB_A)
    # 3.5B: arithmetic births counts and PTR (cell mean of annual levels), geometric mean for GDP per capita.
    write_table_35(panel_a,hc,ann,births)

    set_figure_style()

    # 3.1 source audit, school years 1980–2009. Filled-marker ring = cohort input year.
    fig,axes=panels("sources","Pupils per teacher")
    style={"UIS":("o",".12"),"WDI archive":("s",".4"),"spliced":("^",".22"),"interpolated":("x",".6"),"England DfE":("D",".12"),"SSB":("o",".12")}
    for ax,iso in zip(axes.flat,ORDER):
        z=ptr[(ptr.iso3c==iso)&ptr.year.between(1980,2009)&ptr.ptr.notna()].sort_values("year")
        ax.plot(z.year,z.ptr,color=".7",lw=.8,zorder=1)
        for source,sg in z.groupby("source"):
            marker,color=style.get(source,("o",".5"))
            ax.scatter(sg.year,sg.ptr,marker=marker,s=20,color=color,label=source,zorder=3)
        g=ann[ann.iso3c==iso].merge(hc[["iso3c","band"]],on=["iso3c","band"])
        used=set()
        for _,r in g.iterrows():
            for y in (math.floor(r.birth_year+r.m),math.ceil(r.birth_year+r.m)):
                if pd.notna(r.ln_ptr):used.add(y)
        uu=z[z.year.isin(used)]
        ax.scatter(uu.year,uu.ptr,facecolors="none",edgecolors="black",s=66,linewidths=.65,zorder=4)
        ax.set_xlim(1979,2010)
    keys=[("UIS", "o"),("WDI archive","s"),("England DfE","D"),("Spliced","^"),("Interpolated","x")]
    handles=[Line2D([0],[0],marker=m,color=".3",linestyle="",markersize=6,label=k) for k,m in keys]
    handles.append(Line2D([0],[0],marker="o",markerfacecolor="none",markeredgecolor="black",color="none",markersize=9,label="Used by headline cohorts"))
    fig.legend(handles=handles,loc="lower center",ncol=6,bbox_to_anchor=(.5,.01),frameon=False,fontsize=8)
    export(fig,"ch3_fig1_ptr_sources")

    # 3.2 births in levels, index 1973=100; trend fitted only to retained cohort years.
    fig,axes=panels("births","Births index (1973 = 100)")
    paths=[]
    for ax,iso in zip(axes.flat,ORDER):
        z=births[(births.iso3c==iso)&births.year.between(1973,1997)].sort_values("year")
        idx=100*z.births_wpp.to_numpy()/z.loc[z.year==1973,"births_wpp"].iloc[0]
        yrs=z.year.to_numpy()
        retained=set(ann[ann.iso3c==iso].merge(hc[["iso3c","band"]],on=["iso3c","band"]).birth_year)
        for band in range(5):
            lo=1973+5*band; hi=lo+4
            if not set(range(lo,hi+1)).issubset(retained): ax.axvspan(lo-.5,hi+.5,color=".91",zorder=0)
            elif band%2==0: ax.axvspan(lo-.5,hi+.5,color=".97",zorder=0)
        ax.plot(yrs,idx,color=".15",lw=1.35,label="Births")
        mask=np.isin(yrs,list(retained))
        fit=np.polyfit(yrs[mask],idx[mask],1)
        ax.plot(yrs[mask],np.polyval(fit,yrs[mask]),color=".45",lw=1.2,ls="--",label="Trend on retained cohorts")
        ax.set_xlim(1972.5,1997.5)
        ax.set_xticks([1973,1983,1993,1997]);ax.tick_params(axis="x",labelrotation=35)
        paths.append((iso,int(np.argmin(idx)+1973),int(np.argmax(idx)+1973),round(float(idx[-1]-idx[0]),1),round(float(fit[0]*24),1)))
    fig.legend(handles=[Line2D([0],[0],color=".15",lw=1.5,label="Births"),Line2D([0],[0],color=".45",lw=1.5,ls="--",label="Trend on retained cohorts")],loc="lower center",ncol=2,bbox_to_anchor=(.5,.01),frameon=False)
    export(fig,"ch3_fig2_births")

    # 3.3 Figure 3.1: annual log births (left axis) and annual PTR in pupils per teacher (right axis), detrended.
    residual_patterns=fig_detrended(ann,hc)

    # Machine-readable checks and pattern data for the chapter tables.
    pd.DataFrame(paths,columns=["iso3c","births_trough_year","births_peak_year","births_index_change_1973_1997_points","retained_trend_change_per_24y_points"]).to_csv(OUT/"_births_patterns.csv",index=False)
    write_detrended_patterns(residual_patterns)
    checks={"countries":12,"cells":49,"respondents":23641,"cohort_min":1973,"cohort_max":1997,"ptr_inputs":int(pooled.ptr_inputs),"ptr_source_shares_pct":{k:round(float(shares[k]),6) for k in shares.index},"sample_flow":{"participants":23,"public_files":22,"after_tenyear_exclusions":18,"after_switzerland":17,"retained":12}}
    (OUT/"checks.json").write_text(json.dumps(checks,indent=2)+"\n",encoding="utf-8")
    print(json.dumps(checks,indent=2))

if __name__=="__main__": main()
