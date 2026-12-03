"""
Build the benchmark figures (Figures 2–5) from the frozen result files.

Every number comes from the result workbooks — nothing is typed in by hand — so the
figures can be rebuilt exactly whenever results change.

Inputs (defaults = validation/results/, where the final results were copied):
  b1_civic_results.xlsx     -> Figure 2  CIViC external validation
  b3_ablation_results.xlsx  -> Figure 3  component ablation
  b2_temporal_results.xlsx  -> Figure 4  temporal rediscovery
  b0_case_studies.xlsx      -> Figure 5  case studies + runtime scaling
  (optional) --fulltext-abstract / --fulltext-full: two b1 result workbooks on the same
  development papers, abstract-only vs --use-pmc-fulltext -> Figure 5c

Outputs: figures/FigN_*.pdf (vector, for the journal), .svg (editable in Illustrator /
Inkscape), .png (300 dpi preview), plus figures/figure_source_data.xlsx (every plotted value).

Usage: python benchmarks/make_figures.py [--results validation/results] [--out figures]
"""
from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

# ── Style: one palette for every figure (validated: CVD-safe, adjacent ΔE ≥ 12.6) ──────
C_MM = "#257de0"        # megaMine (slot 1, blue)
C_PT = "#f47230"        # PubTator3 (slot 2, orange)
C_VER = "#00b894"       # megaMine verified subset (slot 3, aqua)
C_NEUTRAL = "#a3a3a3"   # baselines / ceilings / "all papers"
C_LIGHT = "#d9d9d9"
C_RES = "#ec4647"       # resistance evidence
C_TEXT = "#191919"
C_TEXT2 = "#666666"
TIER = ["#84b9f3", "#338ced", "#1757ac"]  # ordinal blue: keyword -> context -> direct

MM = 1 / 25.4
FULL_W = 180 * MM       # double-column width
plt.rcParams.update({
    "font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "font.size": 7, "axes.titlesize": 8, "axes.labelsize": 7, "xtick.labelsize": 6.5,
    "ytick.labelsize": 6.5, "legend.fontsize": 6.5, "axes.linewidth": 0.6,
    "axes.edgecolor": C_TEXT2, "axes.labelcolor": C_TEXT, "xtick.color": C_TEXT2,
    "ytick.color": C_TEXT2, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
    "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True,
    "grid.color": "#ececec", "grid.linewidth": 0.5, "axes.axisbelow": True,
    "pdf.fonttype": 42, "svg.fonttype": "none", "legend.frameon": False,
})

SOURCE: dict = {}  # sheet name -> DataFrame of plotted values


def panel(ax, letter, title=None):
    ax.text(-0.14, 1.06, letter, transform=ax.transAxes, fontsize=10, fontweight="bold", va="bottom")
    if title:
        ax.set_title(title, loc="left", fontsize=7.5, color=C_TEXT, pad=8)


def save(fig, out: Path, name: str):
    out.mkdir(parents=True, exist_ok=True)
    for ext in ("pdf", "svg", "png"):
        fig.savefig(out / f"{name}.{ext}", dpi=300 if ext == "png" else None, bbox_inches="tight")
    plt.close(fig)
    print(f"   🖼  {out / name}.pdf/.svg/.png")


def bar_ci(ax, labels, vals, lo, hi, colors, pct=True, ylim=None):
    x = np.arange(len(labels))
    v = np.asarray(vals, float)
    err = None
    if lo is not None:
        err = np.vstack([v - np.asarray(lo, float), np.asarray(hi, float) - v])
        err = np.where(np.isnan(err), 0, err)
    ax.bar(x, v, width=0.62, color=colors, edgecolor="white", linewidth=1.2)
    if err is not None:
        ax.errorbar(x, v, yerr=err, fmt="none", ecolor=C_TEXT, elinewidth=0.7, capsize=2.5, capthick=0.7)
    top = (np.asarray(hi, float) if hi is not None else v)
    for xi, vi, ti in zip(x, v, np.where(np.isnan(top), v, top)):
        ax.text(xi, ti + (0.02 if pct else 0.02 * np.nanmax(v)), f"{100*vi:.1f}%" if pct else f"{vi:g}",
                ha="center", va="bottom", fontsize=6.5, color=C_TEXT)
    ax.set_xticks(x, labels)
    if pct:
        ax.set_ylim(0, ylim or 1.0)
        ax.yaxis.set_major_formatter(matplotlib.ticker.PercentFormatter(1.0, decimals=0))
    ax.grid(axis="x", visible=False)


def ratio_ci(num, den, n_boot=2000, seed=20261201):
    """Ratio-of-sums with a percentile bootstrap over PMIDs (for the precision lower bound)."""
    num, den = np.asarray(num, float), np.asarray(den, float)
    keep = ~np.isnan(num) & ~np.isnan(den)
    num, den = num[keep], den[keep]
    if den.sum() == 0:
        return np.nan, np.nan, np.nan
    rng = np.random.default_rng(seed)
    b = []
    for _ in range(n_boot):
        i = rng.integers(0, len(num), len(num))
        if den[i].sum():
            b.append(num[i].sum() / den[i].sum())
    return num.sum() / den.sum(), np.quantile(b, .025), np.quantile(b, .975)


# ───────────────────────────── Figure 2: CIViC ─────────────────────────────
def figure2(path: Path, out: Path):
    met = pd.read_excel(path, sheet_name="metrics")
    per = pd.read_excel(path, sheet_name="per_pmid")
    get = lambda s, m: met[(met.system == s) & (met.metric == m)].iloc[0] if len(met[(met.system == s) & (met.metric == m)]) else None
    MMs, VERs, PTs, COs = "megaMine (all rows)", "megaMine (verified rows)", "PubTator3 relations", "Co-occurrence baseline"
    has_pt = PTs in set(met.system)

    fig = plt.figure(figsize=(FULL_W, 118 * MM))
    gs = fig.add_gridspec(2, 3, hspace=0.75, wspace=0.42)

    # a. recall
    ax = fig.add_subplot(gs[0, 0]); panel(ax, "a", "Curated pair recovered")
    rows = [(s, lab, c) for s, lab, c in [(MMs, "megaMine", C_MM), (PTs, "PubTator3", C_PT),
                                          (COs, "Abstract\nceiling", C_NEUTRAL)] if get(s, "pair_any") is not None]
    r = [get(s, "pair_any") for s, _, _ in rows]
    bar_ci(ax, [l for _, l, _ in rows], [x.value for x in r], [x.ci_low for x in r], [x.ci_high for x in r],
           [c for *_, c in rows], ylim=0.85)
    ax.set_ylabel("PMIDs (%)")
    SOURCE["Fig2a_recall"] = pd.DataFrame([{"system": l, "value": x.value, "ci_low": x.ci_low, "ci_high": x.ci_high}
                                           for (_, l, _), x in zip(rows, r)])

    # b. precision lower bound (ratio of sums, bootstrap over PMIDs)
    ax = fig.add_subplot(gs[0, 1]); panel(ax, "b", "Supported by CIViC")
    prec = []
    for s, lab, c in [(MMs, "megaMine", C_MM), (VERs, "megaMine\nverified", C_VER), (PTs, "PubTator3", C_PT)]:
        g = per[per.system == s]
        if len(g) and g.pred_pairs.notna().any():
            v, lo, hi = ratio_ci(g.pred_pairs_in_civic, g.pred_pairs)
            prec.append((lab, c, v, lo, hi, int(g.pred_pairs_in_civic.sum()), int(g.pred_pairs.sum())))
    bar_ci(ax, [p[0] for p in prec], [p[2] for p in prec], [p[3] for p in prec], [p[4] for p in prec],
           [p[1] for p in prec], ylim=0.85)
    ax.set_ylabel("Predicted pairs (%)")
    ax.set_xlabel("precision lower bound (CIViC is not exhaustive)", fontsize=5.8, color=C_TEXT2, labelpad=6)
    SOURCE["Fig2b_precision_lb"] = pd.DataFrame(prec, columns=["system", "color", "value", "ci_low", "ci_high",
                                                               "supported", "predicted"]).drop(columns="color")

    # c. direction accuracy
    ax = fig.add_subplot(gs[0, 2]); panel(ax, "c", "Direction correct")
    d = [(lab, c, get(s, "direction_accuracy")) for s, lab, c in
         [(MMs, "megaMine", C_MM), (VERs, "megaMine\nverified", C_VER)] if get(s, "direction_accuracy") is not None]
    bar_ci(ax, [x[0] for x in d], [x[2].value for x in d], [x[2].ci_low for x in d], [x[2].ci_high for x in d],
           [x[1] for x in d], ylim=1.05)
    ax.set_ylabel("Recovered pairs (%)")
    ax.set_xlabel("sensitivity vs resistance; PubTator3 gives none", fontsize=5.8, color=C_TEXT2, labelpad=6)
    SOURCE["Fig2c_direction"] = pd.DataFrame([{"system": x[0].replace("\n", " "), "value": x[2].value,
                                               "ci_low": x[2].ci_low, "ci_high": x[2].ci_high, "pairs": x[2].note}
                                              for x in d])

    # d. recall by cancer group (groups with ≥10 PMIDs)
    ax = fig.add_subplot(gs[1, 0:2]); panel(ax, "d", "Recall by cancer group (groups with ≥10 papers)")
    pm = per[per.system == MMs]
    counts = pm.cancer_group.value_counts()
    groups = [g for g in counts.index if counts[g] >= 10]
    recs = []
    for s, lab, c, dx in [(MMs, "megaMine", C_MM, -0.18), (PTs, "PubTator3", C_PT, 0.18), (COs, "Abstract ceiling", C_NEUTRAL, 0.0)]:
        g = per[(per.system == s) & per.cancer_group.isin(groups)]
        if g.empty:
            continue
        m = g.groupby("cancer_group").pair_any.mean().reindex(groups)
        x = np.arange(len(groups))
        if s == COs:
            ax.scatter(x, m.values, marker="_", s=120, linewidths=1.4, color=C_NEUTRAL, zorder=2, label=lab)
        else:
            ax.scatter(x + dx, m.values, s=22, color=c, edgecolors="white", linewidths=0.8, zorder=3, label=lab)
        recs += [{"cancer_group": k, "system": lab, "recall": v, "n_pmids": int(counts[k])} for k, v in m.items()]
    ax.set_xticks(np.arange(len(groups)), [f"{g.replace('_', ' ')}\n(n={counts[g]})" for g in groups], fontsize=5.8)
    ax.set_ylim(0, 1.02); ax.yaxis.set_major_formatter(matplotlib.ticker.PercentFormatter(1.0, decimals=0))
    ax.set_ylabel("PMIDs (%)"); ax.grid(axis="x", visible=False)
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.32), ncol=3)
    SOURCE["Fig2d_by_cancer"] = pd.DataFrame(recs)

    # e. agreement between megaMine and PubTator3
    ax = fig.add_subplot(gs[1, 2]); panel(ax, "e", "Papers recovered by each tool")
    if has_pt:
        a = per[per.system == MMs].set_index("pmid").pair_any.astype(bool)
        b = per[per.system == PTs].set_index("pmid").pair_any.reindex(a.index).fillna(False).astype(bool)
        cats = [("Both", int((a & b).sum()), C_TEXT2), ("megaMine\nonly", int((a & ~b).sum()), C_MM),
                ("PubTator3\nonly", int((~a & b).sum()), C_PT), ("Neither", int((~a & ~b).sum()), C_LIGHT)]
        y = np.arange(len(cats))[::-1]
        ax.barh(y, [c[1] for c in cats], color=[c[2] for c in cats], height=0.6, edgecolor="white", linewidth=1.2)
        for yi, (lab, n, _) in zip(y, cats):
            ax.text(n + max(1, 0.01 * len(a)), yi, str(n), va="center", fontsize=6.5, color=C_TEXT)
        ax.set_yticks(y, [c[0] for c in cats]); ax.grid(axis="y", visible=False)
        nm, npt = cats[1][1], cats[2][1]
        from math import comb
        n = nm + npt
        p = min(1.0, 2 * sum(comb(n, k) for k in range(0, min(nm, npt) + 1)) / 2 ** n) if n else 1.0
        ax.set_xlim(0, max(c[1] for c in cats) * 1.2)
        ax.set_xlabel(f"PMIDs  (McNemar p = {p:.2f})")
        SOURCE["Fig2e_overlap"] = pd.DataFrame([{"category": c[0].replace("\n", " "), "pmids": c[1]} for c in cats]
                                               + [{"category": "McNemar exact p", "pmids": p}])
    save(fig, out, "Fig2_CIViC_validation")


# ───────────────────────────── Figure 3: ablation ─────────────────────────────
AREA_LABEL = {"egfr_nsclc": "EGFR·NSCLC", "kras_g12c": "KRAS G12C", "braf_mel": "BRAF·melanoma",
              "her2_breast": "HER2·breast", "alk_nsclc": "ALK·NSCLC", "bcr_abl_cml": "BCR-ABL·CML",
              "brca_parp": "BRCA·PARPi"}


def figure3(path: Path, out: Path):
    t = pd.read_excel(path, sheet_name="ablation")
    t["area"] = t.report.str.replace("_report.xlsx", "", regex=False)
    t = t[t.area.isin(AREA_LABEL)]
    areas = [a for a in AREA_LABEL if a in set(t.area)]
    pick = lambda cfg, col: t[t.configuration == cfg].set_index("area")[col].reindex(areas)
    FULL, RAW = "FULL megaMine", "− cancer normalization (raw labels)"
    KW, CTX = "− resistance refinement (keyword 'resistance')", "resistance = context tier"

    fig, axes = plt.subplots(1, 3, figsize=(FULL_W, 70 * MM), sharey=True, gridspec_kw={"wspace": 0.18})
    y = np.arange(len(areas))[::-1]
    labels = [AREA_LABEL[a] for a in areas]

    # a. triplets with ≥3 papers: normalization on/off (dumbbell)
    ax = axes[0]; panel(ax, "a", "Groups with ≥3 papers")
    raw, full = pick(RAW, "triplets_with_>=3_papers"), pick(FULL, "triplets_with_>=3_papers")
    ax.hlines(y, raw, full, color=C_LIGHT, linewidth=2, zorder=1)
    ax.scatter(raw, y, s=26, color=C_NEUTRAL, edgecolors="white", linewidths=0.8, zorder=2, label=f"Raw cancer labels (Σ {int(raw.sum())})")
    ax.scatter(full, y, s=26, color=C_MM, edgecolors="white", linewidths=0.8, zorder=3, label=f"Normalized, megaMine (Σ {int(full.sum())})")
    ax.set_yticks(y, labels); ax.set_xlabel("Gene–drug–cancer groups"); ax.grid(axis="y", visible=False)
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.2), ncol=1)

    # b. contradiction-eligible triplets by resistance tier
    ax = axes[1]; panel(ax, "b", "Candidate contradictions")
    tiers = [(KW, "Keyword 'resistance'"), (CTX, "Context tier"), (FULL, "Direct evidence (megaMine)")]
    h = 0.24
    for i, (cfg, lab) in enumerate(tiers):
        v = pick(cfg, "contradiction_eligible")
        ax.barh(y + (1 - i) * h, v, height=h, color=TIER[i], edgecolor="white", linewidth=0.8, label=f"{lab} (Σ {int(v.sum())})")
    ax.set_xlabel("Gene–drug–cancer groups"); ax.grid(axis="y", visible=False)
    ax.tick_params(axis="y", length=0)
    ax.xaxis.set_major_locator(matplotlib.ticker.MaxNLocator(integer=True))
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.2), ncol=1)

    # c. share of papers labelled resistance, by tier
    ax = axes[2]; panel(ax, "c", "Papers labelled 'resistance'")
    for i, (cfg, lab) in enumerate(tiers):
        v = pick(cfg, "resistance_share_overall")
        ax.scatter(v, y, s=26, color=TIER[i], edgecolors="white", linewidths=0.8, zorder=3, label=lab)
    ax.set_xlim(0, 0.7); ax.grid(axis="y", visible=False); ax.tick_params(axis="y", length=0)
    ax.xaxis.set_major_formatter(matplotlib.ticker.PercentFormatter(1.0, decimals=0))
    ax.set_xlabel("Papers (%)")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.2), ncol=1)

    SOURCE["Fig3_ablation"] = t[t.configuration.isin([FULL, RAW, KW, CTX])][
        ["area", "configuration", "triplets", "triplets_with_>=3_papers", "contradiction_eligible", "resistance_share_overall"]]
    save(fig, out, "Fig3_ablation")


# ───────────────────────────── Figure 4: temporal ─────────────────────────────
MECH_LABEL = {"T790M": "EGFR T790M", "C797S": "EGFR C797S", "T315I": "ABL1 T315I", "G1202R": "ALK G1202R",
              "METamp": "MET amplification", "ESR1mut": "ESR1 mutations", "NRASQ61": "NRAS Q61",
              "KRAS_Y96D": "KRAS Y96D"}


def figure4(path: Path, out: Path):
    sm = pd.read_excel(path, sheet_name="summary")
    ys = pd.read_excel(path, sheet_name="yearly_series")
    events = list(sm.event)
    n = len(events); cols = 4; rws = -(-n // cols)
    fig = plt.figure(figsize=(FULL_W, (44 * rws + 52) * MM))
    gs = fig.add_gridspec(rws + 1, cols, height_ratios=[1] * rws + [1.15], hspace=0.95, wspace=0.35)
    letters = "abcdefghijklmnop"
    for k, eid in enumerate(events):
        ax = fig.add_subplot(gs[k // cols, k % cols])
        s = ys[ys.event == eid]; row = sm[sm.event == eid].iloc[0]
        ax.bar(s.year, s.mech_papers, width=0.8, color=C_LIGHT, label="mentions mechanism")
        ax.bar(s.year, s.mech_resist_papers, width=0.8, color=C_RES, label="as direct resistance")
        ax.axvline(row.documented_year, ls="--", lw=0.8, color=C_TEXT)
        top = max(2, s.mech_papers.max()) * 1.3
        ax.set_ylim(0, top)
        if pd.notna(row.detected_year):
            ax.scatter([row.detected_year], [top * 0.93], marker="v", s=22, color=C_RES, zorder=4, clip_on=False)
        ax.set_title(MECH_LABEL.get(eid, eid), loc="left", fontsize=7, pad=3)
        ax.text(-0.22, 1.08, letters[k], transform=ax.transAxes, fontsize=10, fontweight="bold")
        ax.yaxis.set_major_locator(matplotlib.ticker.MaxNLocator(integer=True, nbins=4))
        ax.xaxis.set_major_locator(matplotlib.ticker.MaxNLocator(integer=True, nbins=4))
        ax.tick_params(labelsize=5.8); ax.grid(axis="x", visible=False)
        if k % cols == 0:
            ax.set_ylabel("Papers", fontsize=6.5)
    handles = [plt.Rectangle((0, 0), 1, 1, color=C_LIGHT), plt.Rectangle((0, 0), 1, 1, color=C_RES),
               Line2D([0], [0], ls="--", lw=0.8, color=C_TEXT),
               Line2D([0], [0], marker="v", ls="none", ms=5, color=C_RES)]
    fig.legend(handles, ["Paper mentions the mechanism", "…as direct resistance", "Landmark report",
                         "megaMine detection (≥2 papers/year)"], loc="upper center", bbox_to_anchor=(0.5, 0.955), ncol=4)

    # summary panel: lag per mechanism
    ax = fig.add_subplot(gs[rws, :]); panel(ax, letters[n], "Detection relative to the landmark report")
    order = sm.sort_values(["lag_years"], na_position="last")
    x = np.arange(len(order))
    lag = order.lag_years
    det = lag.notna()
    ax.bar(x[det], lag[det], width=0.55, color=C_MM, edgecolor="white", linewidth=1)
    for xi, l in zip(x[det], lag[det]):
        ax.text(xi, l + 0.15, f"+{int(l)} y", ha="center", fontsize=6.5)
    for xi in x[~det]:
        ax.text(xi, 0.2, "not\ndetected", ha="center", va="bottom", fontsize=6, color=C_TEXT2)
    ax.axhline(0, color=C_TEXT, lw=0.6)
    ax.set_xticks(x, [MECH_LABEL.get(e, e) for e in order.event], rotation=0, fontsize=6)
    ax.set_ylabel("Lag (years)"); ax.grid(axis="x", visible=False)
    ax.set_ylim(0, max(2, float(np.nanmax(lag)) + 1.5) if det.any() else 2)
    early = int(sm["early_hits_(<=doc-3)"].sum()) if "early_hits_(<=doc-3)" in sm else 0
    ax.text(0.99, 0.92, f"False early signals (≥3 y before landmark): {early}", transform=ax.transAxes,
            ha="right", fontsize=6.5, color=C_TEXT)
    SOURCE["Fig4_temporal_summary"] = sm
    SOURCE["Fig4_temporal_yearly"] = ys
    save(fig, out, "Fig4_temporal_rediscovery")


# ───────────────────────────── Figure 5: cases & scaling ─────────────────────────────
def figure5(path: Path, out: Path, ft_abs: Path | None, ft_full: Path | None):
    cases = pd.read_excel(path, sheet_name="cases")
    try:
        scale = pd.read_excel(path, sheet_name="scaling")
    except ValueError:
        scale = pd.DataFrame()
    have_ft = ft_abs and ft_full and Path(ft_abs).exists() and Path(ft_full).exists()
    ncol = 3 if have_ft else 2
    fig, axes = plt.subplots(1, ncol, figsize=(FULL_W, 62 * MM), gridspec_kw={"wspace": 0.5})

    # a. papers and verified share per clinical area
    ax = axes[0]; panel(ax, "a", "Seven clinical areas")
    c = cases[cases.case.isin(AREA_LABEL)].copy()
    c["label"] = c.case.map(AREA_LABEL)
    y = np.arange(len(c))[::-1]
    ax.barh(y, c.papers, color=C_MM, height=0.6, edgecolor="white", linewidth=1)
    for yi, (p, r, g, d) in zip(y, c[["papers", "rows", "genes", "drugs"]].values):
        ax.text(p + 3, yi, f"{int(r)} rows · {int(g)} genes · {int(d)} drugs", va="center", fontsize=5.8, color=C_TEXT2)
    ax.set_yticks(y, c.label); ax.set_xlabel("Papers with evidence"); ax.grid(axis="y", visible=False)
    ax.set_xlim(0, c.papers.max() * 1.9)
    SOURCE["Fig5a_cases"] = c.drop(columns="label")

    # b. runtime scaling
    ax = axes[1]; panel(ax, "b", "Runtime scaling")
    if not scale.empty:
        ax.plot(scale.max_records, scale.minutes, color=C_MM, lw=2, marker="o", ms=4,
                markeredgecolor="white", markeredgewidth=1)
        k = np.polyfit(scale.max_records, scale.minutes, 1)
        sec = 60 * k[0]
        for x_, m_ in zip(scale.max_records, scale.minutes):
            ax.annotate(f"{m_:.0f} min", (x_, m_), xytext=(4, -10), textcoords="offset points", fontsize=6)
        ax.text(0.03, 0.95, f"≈{sec:.1f} s per record\n≈{3600/sec:.0f} records per hour", transform=ax.transAxes,
                va="top", fontsize=6.5, color=C_TEXT)
        ax.set_xlabel("Records requested"); ax.set_ylabel("Wall-clock time (min)")
        ax.set_ylim(0, scale.minutes.max() * 1.25)
        SOURCE["Fig5b_scaling"] = scale.assign(seconds_per_record_fit=sec)

    # c. abstract vs full text (same development papers)
    if have_ft:
        ax = axes[2]; panel(ax, "c", "Abstract vs full text\n(same 300 development papers)")
        rows = []
        for lab, p in [("Abstract", ft_abs), ("Full text", ft_full)]:
            m = pd.read_excel(p, sheet_name="metrics"); pp = pd.read_excel(p, sheet_name="per_pmid")
            g = pp[pp.system == "megaMine (all rows)"]
            rec = m[(m.system == "megaMine (all rows)") & (m.metric == "pair_any")].iloc[0].value
            prc = g.pred_pairs_in_civic.sum() / g.pred_pairs.sum()
            rows.append({"mode": lab, "recall": rec, "precision_lb": prc, "pairs": int(g.pred_pairs.sum())})
        r = pd.DataFrame(rows)
        x = np.arange(2); w = 0.36
        ax.bar(x - w / 2, r.recall, w, color=C_MM, edgecolor="white", label="Pair recall")
        ax.bar(x + w / 2, r.precision_lb, w, color=C_NEUTRAL, edgecolor="white", label="Precision (lower bound)")
        for i, row in r.iterrows():
            ax.text(i - w / 2, row.recall + 0.02, f"{100*row.recall:.0f}%", ha="center", fontsize=6)
            ax.text(i + w / 2, row.precision_lb + 0.02, f"{100*row.precision_lb:.0f}%", ha="center", fontsize=6)
            ax.text(i, -0.17, f"{row.pairs} pairs", ha="center", fontsize=5.8, color=C_TEXT2, transform=ax.get_xaxis_transform())
        ax.set_xticks(x, r["mode"]); ax.set_ylim(0, 0.8); ax.grid(axis="x", visible=False)
        ax.yaxis.set_major_formatter(matplotlib.ticker.PercentFormatter(1.0, decimals=0))
        ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.25), ncol=1)
        SOURCE["Fig5c_fulltext"] = r
    save(fig, out, "Fig5_cases_scaling")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--results", default="validation/results")
    ap.add_argument("--out", default="figures")
    ap.add_argument("--fulltext-abstract", help="b1 results workbook, abstract-only development run")
    ap.add_argument("--fulltext-full", help="b1 results workbook, --use-pmc-fulltext development run")
    a = ap.parse_args()
    R, out = Path(a.results), Path(a.out)
    jobs = [("b1_civic_results.xlsx", figure2), ("b3_ablation_results.xlsx", figure3),
            ("b2_temporal_results.xlsx", figure4)]
    for fname, fn in jobs:
        if (R / fname).exists():
            print(f"📊 {fn.__name__} from {R / fname}"); fn(R / fname, out)
        else:
            print(f"   ⏭  {R / fname} not found — skipped")
    if (R / "b0_case_studies.xlsx").exists():
        print("📊 figure5"); figure5(R / "b0_case_studies.xlsx", out,
                                     Path(a.fulltext_abstract) if a.fulltext_abstract else None,
                                     Path(a.fulltext_full) if a.fulltext_full else None)
    if SOURCE:
        with pd.ExcelWriter(out / "figure_source_data.xlsx") as xw:
            for k, v in SOURCE.items():
                v.to_excel(xw, sheet_name=k[:31], index=False)
        print(f"   📄 {out / 'figure_source_data.xlsx'}  (every plotted value)")


if __name__ == "__main__":
    main()
