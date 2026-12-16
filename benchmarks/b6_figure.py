#!/usr/bin/env python3
"""Figure 8 — patient-level drug ranking (B6 per-query → B6 knowledge base knowledge base).

Reads the two per-patient result workbooks and draws:
  a  hit@k curve (k = 1–10): share of patients whose first CIViC-supported drug is within the top k
  b  top-1 hit rate per arm, v1 (open) vs v2 (filled), 95% bootstrap CI (top-10 in source data)
  c  resistant drug within the top 10 (lower is better), same layout
  d  patients with an empty drug list, v1 vs v2

Usage:
  python benchmarks/b6_figure.py \
      --v1 benchmark_results/b6_patient/b6_patient_results.xlsx \
      --v2 benchmark_results/b6_kb/b6_kb_results.xlsx \
      --out figures [--patients test] [--level gene]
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

import make_figures as mf
from make_figures import C_MM, C_CM, C_NEUTRAL, C_LIGHT, C_RES, C_TEXT, C_TEXT2, FULL_W, MM, panel, save

RNG = np.random.default_rng(20240607)
ARMS = ["megaMine strict", "megaMine relaxed", "megaMine relaxed+", "Hybrid", "Mention count"]
SHORT = {"megaMine strict": "megaMine\nstrict", "megaMine relaxed": "megaMine\nrelaxed",
         "megaMine relaxed+": "megaMine\nrelaxed+", "Hybrid": "Hybrid", "Mention count": "Mention\ncount"}


def boot(x: np.ndarray, n=2000):
    x = np.asarray(x, float)
    if len(x) == 0:
        return np.nan, np.nan, np.nan
    b = x[RNG.integers(0, len(x), (n, len(x)))].mean(1)
    return x.mean(), np.quantile(b, .025), np.quantile(b, .975)


def primary_arm(summ: pd.DataFrame) -> str:
    dev = summ[(summ.truth_level == "gene") & (summ.patients == "dev") & summ.arm.str.startswith("megaMine")]
    if dev.empty:
        return "megaMine strict"
    dev = dev.assign(u=dev.top10.fillna(0) - dev.resist_in_top10.fillna(0))
    return dev.sort_values("u", ascending=False).arm.iloc[0]


def subset(pp, level, patients):
    t = pp[pp.truth_level == level]
    return t if patients == "all" else t[t.split == patients]


def mcnemar_p(summ, level, patients, arm, metric):
    r = summ[(summ.truth_level == level) & (summ.patients == patients) &
             (summ.arm == f"McNemar {arm} vs Mention count ({metric})")]
    return float(r.p.iloc[0]) if len(r) and pd.notna(r.p.iloc[0]) else None


def fmt_p(p):
    return "" if p is None else (f"p={p:.3f}" if p >= 0.001 else "p<0.001")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--v1", required=True)
    ap.add_argument("--v2", required=True)
    ap.add_argument("--out", default="figures")
    ap.add_argument("--patients", default="test", choices=["test", "dev", "all"])
    ap.add_argument("--level", default="gene", choices=["gene", "variant", "gene_AB", "variant_AB"])
    a = ap.parse_args()
    out = Path(a.out); out.mkdir(parents=True, exist_ok=True)

    S1, P1 = (pd.read_excel(a.v1, sheet_name=s) for s in ("summary", "per_patient"))
    S2, P2 = (pd.read_excel(a.v2, sheet_name=s) for s in ("summary", "per_patient"))
    prim1, prim2 = primary_arm(S1), primary_arm(S2)
    print(f"primary arm (chosen on dev): v1 = {prim1}, v2 = {prim2}")
    T1, T2 = subset(P1, a.level, a.patients), subset(P2, a.level, a.patients)
    E1, E2 = T1[T1.n_sens > 0], T2[T2.n_sens > 0]
    R1, R2 = T1[T1.n_res > 0], T2[T2.n_res > 0]
    n_pat = E2[E2.arm == prim2].shape[0]

    fig = plt.figure(figsize=(FULL_W, 128 * MM))
    gs = fig.add_gridspec(2, 2, hspace=0.62, wspace=0.42, width_ratios=[1, 1.15])
    src = {}

    # ── a. hit@k curves ──
    ax = fig.add_subplot(gs[0, 0])
    panel(ax, "a", f"Hit@k ({a.patients} patients, n={n_pat})")
    ks = np.arange(1, 11)
    curves = [(E2, prim2, C_MM, "-", f"megaMine v2 ({prim2.replace('megaMine ', '')})"),
              (E2, "Hybrid", C_CM, "-", "Hybrid v2"),
              (E2, "Mention count", C_NEUTRAL, "-", "Mention count"),
              (E1, prim1, C_MM, (0, (2, 1.5)), f"megaMine v1 ({prim1.replace('megaMine ', '')})")]
    rows = []
    hy, mc = E2[E2.arm == "Hybrid"].first_hit_rank.values, E2[E2.arm == "Mention count"].first_hit_rank.values
    same_hybrid = len(hy) == len(mc) and np.array_equal(np.nan_to_num(hy, nan=-1), np.nan_to_num(mc, nan=-1))
    if same_hybrid:          # identical curve would be hidden under mention count
        curves = [c for c in curves if c[1] != "Hybrid"]
        curves[1] = (E2, "Mention count", C_NEUTRAL, "-", "Mention count (= Hybrid v2)")
    for E, arm, col, ls, lab in curves:
        r = E[E.arm == arm].first_hit_rank.values
        st = np.array([boot(np.nan_to_num(r, nan=1e9) <= k) for k in ks])
        lw = 1.8 if ls == "-" else 1.3
        ax.plot(ks, st[:, 0], color=col, lw=lw, ls=ls, marker="o" if ls == "-" else None, ms=2.8,
                markeredgecolor="white", markeredgewidth=0.5, label=lab, alpha=1 if ls == "-" else 0.75)
        if ls == "-":
            ax.fill_between(ks, st[:, 1], st[:, 2], color=col, alpha=0.13, lw=0)
        rows += [{"curve": lab, "k": k, "hit_rate": m, "ci_lo": lo, "ci_hi": hi} for k, (m, lo, hi) in zip(ks, st)]
    ax.set_xticks([1, 2, 3, 5, 10]); ax.set_xlabel("k (top of the ranked list)")
    ax.set_ylabel("Patients with a CIViC drug in top k")
    ax.yaxis.set_major_formatter(matplotlib.ticker.PercentFormatter(1.0, decimals=0))
    ax.set_ylim(0, None)
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.2), ncol=2, fontsize=5.6, handlelength=2.2)
    src["Fig8a_hit_at_k"] = pd.DataFrame(rows)

    # ── b. top-1 hit rate per arm, v1 → v2 ──
    ax = fig.add_subplot(gs[0, 1]); panel(ax, "b", "Best drug ranked first (top-1)")
    rows = []
    y = np.arange(len(ARMS))[::-1]
    for yi, arm in zip(y, ARMS):
        for E, ver, fill, off in [(E1, "v1", False, -0.12), (E2, "v2", True, 0.12)]:
            m, lo, hi = boot(E[E.arm == arm]["top1"].astype(bool).values)
            ax.hlines(yi + off, lo, hi, color=C_MM, lw=1.1)
            ax.scatter(m, yi + off, s=24, zorder=3, color=C_MM if fill else "white", edgecolor=C_MM, linewidth=1)
            rows.append({"arm": arm, "version": ver, "metric": "top1", "rate": m, "ci_lo": lo, "ci_hi": hi})
            m10, lo10, hi10 = boot(E[E.arm == arm]["top10"].astype(bool).values)
            rows.append({"arm": arm, "version": ver, "metric": "top10", "rate": m10, "ci_lo": lo10, "ci_hi": hi10})
    p1 = mcnemar_p(S2, a.level, a.patients, prim2, "top1")
    if p1 is not None:
        yi = y[ARMS.index(prim2)]
        ax.text(0.98, yi, f"v2 vs mention count\n(McNemar) {fmt_p(p1)}", transform=ax.get_yaxis_transform(),
                fontsize=5.6, color=C_TEXT, va="center", ha="right")
    ax.set_yticks(y, [SHORT[x] for x in ARMS], fontsize=6)
    ax.set_xlim(0, 1); ax.xaxis.set_major_formatter(matplotlib.ticker.PercentFormatter(1.0, decimals=0))
    ax.set_xlabel("Patients (95% bootstrap CI)"); ax.grid(axis="y", visible=False)
    h = [Line2D([0], [0], marker="o", ls="none", mfc="white", mec=C_TEXT2, ms=4),
         Line2D([0], [0], marker="o", ls="none", color=C_TEXT2, ms=4)]
    ax.legend(h, ["v1 (per-query search)", "v2 (121k-paper knowledge base)"],
              loc="upper center", bbox_to_anchor=(0.45, -0.2), ncol=2, fontsize=5.8)
    src["Fig8b_top1_top10"] = pd.DataFrame(rows)

    # ── c. resistant drug in top 10 ──
    ax = fig.add_subplot(gs[1, 0]); panel(ax, "c", "Resistant drug in top 10 (lower is better)")
    rows = []
    for yi, arm in zip(y, ARMS):
        for R, ver, fill, off in [(R1, "v1", False, -0.12), (R2, "v2", True, 0.12)]:
            m, lo, hi = boot(R[R.arm == arm].resist_in_top10.astype(bool).values)
            ax.hlines(yi + off, lo, hi, color=C_RES, lw=1.1)
            ax.scatter(m, yi + off, s=22, zorder=3, color=C_RES if fill else "white", edgecolor=C_RES, linewidth=1)
            rows.append({"arm": arm, "version": ver, "resist_in_top10": m, "ci_lo": lo, "ci_hi": hi,
                         "patients": int((R.arm == arm).sum())})
            t_ = R[R.arm == arm]
            if ver == "v1" and len(t_) and (t_.list_len == 0).mean() > 0.5:
                ax.text((hi if hi == hi else m) + 0.03, yi + off, f"{(t_.list_len == 0).mean():.0%} empty lists",
                        va="center", fontsize=5.4, color=C_TEXT2, style="italic")
    ax.set_yticks(y, [SHORT[x] for x in ARMS], fontsize=6)
    ax.set_xlim(0, 1); ax.xaxis.set_major_formatter(matplotlib.ticker.PercentFormatter(1.0, decimals=0))
    ax.set_xlabel(f"Patients with a known resistant drug (n={R2[R2.arm == prim2].shape[0]})")
    ax.grid(axis="y", visible=False)
    src["Fig8c_resistance"] = pd.DataFrame(rows)

    # ── d. empty lists ──
    ax = fig.add_subplot(gs[1, 1]); panel(ax, "d", "Patients left with no drug suggestion")
    rows = []
    for yi, arm in zip(y, ARMS):
        v = []
        for T, ver in [(T1, "v1"), (T2, "v2")]:
            t = T[T.arm == arm]
            v.append((t.list_len == 0).mean() if len(t) else np.nan)
            rows.append({"arm": arm, "version": ver, "empty_share": v[-1], "patients": len(t),
                         "median_list_len": t.list_len.median() if len(t) else np.nan})
        ax.plot(v, [yi, yi], color=C_LIGHT, lw=2.2, zorder=1, solid_capstyle="round")
        ax.scatter(v[0], yi, s=24, color="white", edgecolor=C_MM, linewidth=1, zorder=3)
        ax.scatter(v[1], yi, s=24, color=C_MM, zorder=3)
        if pd.notna(v[0]) and pd.notna(v[1]) and abs(v[0] - v[1]) > 0.04:
            ax.annotate("", (v[1], yi), (v[0], yi), arrowprops=dict(arrowstyle="-|>", color=C_MM, lw=0.8,
                                                                   shrinkA=4, shrinkB=4, mutation_scale=7))
    ax.set_yticks(y, [SHORT[x] for x in ARMS], fontsize=6)
    ax.set_xlim(-0.02, 1); ax.xaxis.set_major_formatter(matplotlib.ticker.PercentFormatter(1.0, decimals=0))
    ax.set_xlabel("Patients with an empty list (open = v1, filled = v2)"); ax.grid(axis="y", visible=False)
    src["Fig8d_empty_lists"] = pd.DataFrame(rows)

    mf.SOURCE.update(src)
    save(fig, out, "Fig8_patient_ranking")
    with pd.ExcelWriter(out / "Fig8_source_data.xlsx") as xw:
        for k, v in src.items():
            v.to_excel(xw, sheet_name=k[:31], index=False)
    print(f"   📄 {out / 'Fig8_source_data.xlsx'}")


if __name__ == "__main__":
    main()
