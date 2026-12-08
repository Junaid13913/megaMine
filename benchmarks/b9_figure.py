"""
Figure 7 — Expert gold standard (CIViCmine annotated corpus, B9), precision–recall style.

  a  Precision–recall on the CIViCmine TEST sentences: megaMine curves (verifier-confidence sweep; abstracts and
     + PMC full text), CIViCmine and the co-occurrence baseline; iso-F1 contours; bootstrap 95% CI crosses
  b  Same for all 800 sentences (test + training; megaMine never saw either; CIViCmine excluded — it trained on them)
  c  Grouped bars: precision and recall on all 800 sentences (abstracts, + full text, verified, co-occurrence)
  d  Why megaMine missed expert relations (manual review of abstract-sentence misses)

Usage:
  python benchmarks/b9_figure.py --abstract benchmark_results/b9_public_gold/b9_public_gold_results.xlsx \
      --fulltext benchmark_results/b9_public_gold_fulltext2/b9_public_gold_results.xlsx --out figures
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from make_figures import C_CM, C_MM, C_NEUTRAL, C_TEXT, C_TEXT2, FULL_W, MM, panel, plt, save
from matplotlib.lines import Line2D

C_MM_LIGHT = "#86c2ba"   # megaMine, abstracts only
RNG = np.random.default_rng(20261204)

MISS_REASONS = [   # manual review of the 49 gold relations missed in abstract sentences
    ("Drug is a class (e.g. 'chemotherapy', 'TKIs')", 22, "scope"),
    ("Non-targetable chemoresistance marker (e.g. P-gp)", 12, "scope"),
    ("Gene name variant (e.g. 'EGF receptor', 'K-ras')", 6, "fix"),
    ("Pair found, different evidence sentence chosen", 6, "fix"),
    ("Drug code or brand name (e.g. PLX4032, Tarceva)", 3, "fix"),
]


def prf(g, p):
    tp = (g & p).sum(); fp = (~g & p).sum(); fn = (g & ~p).sum()
    P = tp / (tp + fp) if tp + fp else np.nan; R = tp / (tp + fn) if tp + fn else np.nan
    F = 2 * P * R / (P + R) if P == P and R == R and P + R else np.nan
    return P, R, F, int(tp), int(fp), int(fn)


def boot(g, p, n=2000):
    idx = RNG.integers(0, len(g), (n, len(g)))
    out = np.array([prf(g[i], p[i])[:3] for i in idx], float)
    q = lambda k: (np.nanquantile(out[:, k], .025), np.nanquantile(out[:, k], .975))
    return q(0), q(1), q(2)


def pr_curve(g, s):
    ts = np.unique(s[s >= 0])[::-1]
    pts = [(prf(g, s >= t)[1], prf(g, s >= t)[0]) for t in ts]   # (recall, precision)
    return np.array(pts) if pts else np.empty((0, 2))


XMAX, YMIN = 0.55, 0.40   # zoomed PR window (all systems except co-occurrence fall inside)


def iso_f1(ax):
    r = np.linspace(0.005, XMAX, 400)
    for f in (0.2, 0.3, 0.4, 0.5):
        p = f * r / (2 * r - f)
        m = (p >= YMIN) & (p <= 1.04) & (2 * r - f > 0)
        if not m.any():
            continue
        ax.plot(r[m], p[m], color="#dcd7d0", lw=0.6, zorder=0)
        i = np.where(m)[0][-1]          # label where the curve leaves the window (bottom/right)
        ax.text(r[i] - 0.004, p[i] + 0.008, f"F1 {f:.1f}", fontsize=4.8, color="#a8a29a", ha="right", va="bottom")


def point(ax, g, p, color, marker, label, filled=True, rows=None, panel_id=""):
    P, R, F, tp, fp, fn = prf(g, p)
    (pl, ph), (rl, rh), _ = boot(g, p)
    ax.errorbar(R, P, xerr=[[R - rl], [rh - R]], yerr=[[P - pl], [ph - P]], fmt="none",
                ecolor=color, elinewidth=0.7, capsize=1.6, alpha=0.9, zorder=3)
    ax.scatter(R, P, s=34, marker=marker, facecolor=color if filled else "white", edgecolor=color,
               linewidth=1.1, zorder=4, label=label)
    rows.append({"panel": panel_id, "system": label, "precision": P, "precision_lo": pl, "precision_hi": ph,
                 "recall": R, "recall_lo": rl, "recall_hi": rh, "f1": F, "TP": tp, "FP": fp, "FN": fn})


def pr_panel(ax, sets, letter, title, rows):
    iso_f1(ax)
    for lab, g, s, col in sets["curves"]:
        c = pr_curve(g, s)
        if len(c):
            ax.step(c[:, 0], c[:, 1], where="post", color=col, lw=1.6, zorder=2)
            rows += [{"panel": letter, "system": lab + " (curve)", "recall": r, "precision": p} for r, p in c]
    for args in sets["points"]:
        if args[3] == "^":          # co-occurrence: recall = 100%, outside the zoom — arrow at the right edge
            P, R_, F, tp, fp, fn = prf(args[0], args[1])
            ax.annotate("", xy=(XMAX, P), xytext=(XMAX - 0.06, P),
                        arrowprops=dict(arrowstyle="-|>", color=C_NEUTRAL, lw=0.8))
            ax.text(XMAX - 0.005, P + 0.012, f"Co-occurrence\n(recall 100%, precision {100 * P:.0f}%)",
                    fontsize=5.1, color=C_TEXT2, ha="right", va="bottom")
            ax.axhline(P, color=C_NEUTRAL, lw=0.6, ls=(0, (3, 2)), zorder=0)
            rows.append({"panel": letter, "system": args[4], "precision": P, "recall": R_, "f1": F, "TP": tp, "FP": fp, "FN": fn})
            continue
        point(ax, *args, rows=rows, panel_id=letter)
    ax.set_xlim(0, XMAX); ax.set_ylim(YMIN, 1.04)
    ax.set_xlabel("Recall (expert relations found)"); ax.set_ylabel("Precision")
    ax.set_xticks([0, .1, .2, .3, .4, .5], ["0%", "", "20%", "", "40%", ""]); ax.set_yticks([.4, .6, .8, 1.0])
    pct = __import__("matplotlib").ticker.PercentFormatter(1.0, decimals=0)
    ax.yaxis.set_major_formatter(pct)
    panel(ax, letter, title)


def ci_str(v):
    import re
    nums = re.findall(r"nan|[-+]?\d*\.?\d+(?:e[-+]?\d+)?", str(v).replace("np.float64", ""))
    vals = [np.nan if x == "nan" else float(x) for x in nums]
    return tuple(vals[:2]) if len(vals) >= 2 else (np.nan, np.nan)


def metric(df, subset, system):
    r = df[(df.subset == subset) & (df.weighting == "unweighted") & (df.system == system)]
    if r.empty:
        return None
    r = r.iloc[0]
    return {"p": r.precision, "p_ci": ci_str(r.precision_ci), "r": r.recall, "r_ci": ci_str(r.recall_ci),
            "TP": int(r.TP), "FP": int(r.FP), "FN": int(r.FN)}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--abstract", required=True, help="b9_public_gold_results.xlsx of the default (abstract) run")
    ap.add_argument("--fulltext", help="b9_public_gold_results.xlsx of the --use-pmc-fulltext run")
    ap.add_argument("--out", default="figures")
    a = ap.parse_args()
    ia = pd.read_excel(a.abstract, sheet_name="items")
    it = pd.read_excel(a.fulltext, sheet_name="items") if a.fulltext else None
    ma = pd.read_excel(a.abstract, sheet_name="metrics")
    mt = pd.read_excel(a.fulltext, sheet_name="metrics") if a.fulltext else None
    for d in [x for x in (ia, it) if x is not None]:
        if "score_megamine" not in d.columns:
            raise SystemExit("items sheet has no 'score_megamine': rerun b9_public_gold.py (new version) with --rows")
        d["key"] = d["sid"].astype(str) + "|" + d["gk"].astype(str) + "|" + d["dk"].astype(str)
    if it is not None:   # align the two runs item by item
        it = it.set_index("key").reindex(ia["key"]).reset_index()

    B = lambda d, c: d[c].fillna(False).astype(bool).values
    S = lambda d, c: pd.to_numeric(d[c], errors="coerce").fillna(-1).values
    rows = []
    fig = plt.figure(figsize=(FULL_W, 140 * MM))
    gs = fig.add_gridspec(2, 3, width_ratios=[1.1, 1.1, 1.2], height_ratios=[1, 1], hspace=0.95, wspace=0.62)

    # a — PR, test sentences, head-to-head with CIViCmine
    te = ia["split"].eq("test").values
    g = B(ia, "gold")[te]
    sets = {"curves": [("megaMine, abstracts", g, S(ia, "score_megamine")[te], C_MM_LIGHT)],
            "points": [(g, B(ia, "pred_megamine")[te], C_MM_LIGHT, "o", "megaMine, abstracts")]}
    if it is not None:
        sets["curves"].append(("megaMine + full text", g, S(it, "score_megamine")[te], C_MM))
        sets["points"].append((g, B(it, "pred_megamine")[te], C_MM, "o", "megaMine + full text"))
    if "pred_civicmine" in ia.columns:
        if "score_civicmine" in ia.columns:
            sets["curves"].append(("CIViCmine", g, S(ia, "score_civicmine")[te], C_CM))
        sets["points"].append((g, B(ia, "pred_civicmine")[te], C_CM, "s", "CIViCmine"))
    sets["points"].append((g, np.ones_like(g), C_NEUTRAL, "^", "Co-occurrence baseline"))
    pr_panel(fig.add_subplot(gs[0, 0]), sets, "a", f"Test sentences ({int(g.sum())} relations)", rows)

    # b — PR, all 800 sentences (megaMine only)
    g2 = B(ia, "gold")
    sets2 = {"curves": [("megaMine, abstracts", g2, S(ia, "score_megamine"), C_MM_LIGHT)],
             "points": [(g2, B(ia, "pred_megamine"), C_MM_LIGHT, "o", "megaMine, abstracts")]}
    if it is not None:
        sets2["curves"].append(("megaMine + full text", g2, S(it, "score_megamine"), C_MM))
        sets2["points"].append((g2, B(it, "pred_megamine"), C_MM, "o", "megaMine + full text"))
    sets2["points"].append((g2, np.ones_like(g2), C_NEUTRAL, "^", "Co-occurrence baseline"))
    ax_b = fig.add_subplot(gs[0, 1])
    pr_panel(ax_b, sets2, "b", f"All sentences ({int(g2.sum())} relations)", rows)
    ax_b.set_ylabel("")

    handles = [Line2D([], [], color=C_MM_LIGHT, lw=1.6, marker="o", ms=4.5, label="megaMine, abstracts")]
    if it is not None:
        handles.append(Line2D([], [], color=C_MM, lw=1.6, marker="o", ms=4.5, label="megaMine + full text"))
    if "pred_civicmine" in ia.columns:
        handles.append(Line2D([], [], color=C_CM, lw=1.6 if "score_civicmine" in ia.columns else 0, marker="s",
                              ms=4.5, label="CIViCmine (test only)"))
    fig.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.35, 0.47), ncol=3, fontsize=6,
               handlelength=1.8, columnspacing=1.4)

    # c — grouped bars, all 800 sentences (kept from the previous version)
    T_ALL = "test+train: all items (megaMine only)"
    MMs, MMv, CO = "megaMine", "megaMine (verified)", "Co-occurrence (every annotated pair)"
    ax = fig.add_subplot(gs[0, 2])
    grp = [("megaMine, abstracts", metric(ma, T_ALL, MMs), C_MM_LIGHT, None)]
    if mt is not None:
        grp += [("megaMine + full text", metric(mt, T_ALL, MMs), C_MM, None),
                ("megaMine + full text, verified", metric(mt, T_ALL, MMv), C_MM, "////")]
    grp.append(("Co-occurrence baseline", metric(ma, T_ALL, CO), C_NEUTRAL, None))
    grp = [x for x in grp if x[1] is not None]
    w = 0.8 / len(grp)
    for j, (lab, m, col, hatch) in enumerate(grp):
        for i, key in enumerate(["p", "r"]):
            x = i + (j - (len(grp) - 1) / 2) * w
            v = m[key]; l, h = m[key + "_ci"]
            b = ax.bar(x, v, w * 0.92, color=col, edgecolor="white", linewidth=0.8, label=lab if i == 0 else None)
            if hatch:
                b[0].set_hatch(hatch)
            if l == l:
                ax.errorbar(x, v, yerr=[[v - l], [h - v]], fmt="none", ecolor=C_TEXT, elinewidth=0.6, capsize=1.6)
            if key == "r" and lab.startswith("Co-occ"):
                continue
            ax.text(x, (h if h == h else v) + 0.025, f"{100 * v:.0f}", ha="center", va="bottom", fontsize=5.4, color=C_TEXT)
            rows.append({"panel": "c", "system": lab, "metric": "precision" if key == "p" else "recall", "value": v,
                         "ci_lo": l, "ci_hi": h, "TP": m["TP"], "FP": m["FP"], "FN": m["FN"]})
    ax.set_xticks([0, 1], ["Precision", "Recall"])
    ax.set_ylim(0, 1.15); ax.set_yticks([0, .25, .5, .75, 1.0]); ax.set_ylabel("Percent")
    ax.yaxis.set_major_formatter(__import__("matplotlib").ticker.PercentFormatter(1.0, decimals=0))
    ax.grid(axis="x", visible=False)
    panel(ax, "c", "Operating points, all sentences")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.12), ncol=1, fontsize=5.8, handlelength=1.2)

    # d — horizontal bars, miss reasons (kept from the previous version)
    ax = fig.add_subplot(gs[1, :2])
    labs = [r[0] for r in MISS_REASONS][::-1]; vals = [r[1] for r in MISS_REASONS][::-1]
    cols = [C_NEUTRAL if r[2] == "scope" else C_MM for r in MISS_REASONS][::-1]
    y = np.arange(len(labs))
    ax.barh(y, vals, color=cols, edgecolor="white", height=0.62)
    for yi, v in zip(y, vals):
        ax.text(v + 0.4, yi, str(v), va="center", fontsize=6.2, color=C_TEXT)
    import textwrap
    ax.set_yticks(y, [textwrap.fill(l, 30) for l in labs], fontsize=5.8)
    ax.set_xlabel(f"Missed expert relations in abstract sentences (n = {sum(vals)})")
    ax.grid(axis="y", visible=False); ax.set_xlim(0, max(vals) * 1.18)
    from matplotlib.patches import Patch
    ax.legend(handles=[Patch(color=C_NEUTRAL, label="Outside megaMine's design scope"),
                       Patch(color=C_MM, label="Fixable limitation (future work)")], loc="lower right", fontsize=5.8)
    panel(ax, "d", "Why relations were missed (manual review)")
    rows += [{"panel": "d", "reason": l, "count": v} for l, v in zip(labs, vals)]

    out = Path(a.out)
    save(fig, out, "Fig7_expert_gold_standard")
    pd.DataFrame(rows).to_excel(out / "Fig7_source_data.xlsx", index=False)
    print(f"   📊 {out / 'Fig7_source_data.xlsx'}")


if __name__ == "__main__":
    main()
