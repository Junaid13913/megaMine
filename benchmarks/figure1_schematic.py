"""
Figure 1 — megaMine overview (illustrated, vector; matplotlib shapes and text only — no generated imagery).

  a  Literature retrieval          b  Entity normalisation        c  Sentence annotation
  d  Evidence extraction and classification (worked example)
  e  Integration and analysis (8 mini illustrations)
  f  Capability table (use modes × modules)

Palette shared with Figures 2–7 (teal / ochre / plum / warm greys; no blue, red or orange).
Usage: python benchmarks/figure1_schematic.py --out figures [--papers 121,852]
"""
from __future__ import annotations

import argparse
import math
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch, Polygon, Circle, Ellipse

# palette
GENE, GENE_L = "#00968a", "#bfe3de"
ALT, ALT_L = "#00594f", "#8fbfb8"
DRUG, DRUG_L = "#c08a12", "#efd9a6"
CANC, CANC_L = "#7d56ad", "#d9c8ec"
CUE, CUE_L = "#8a7566", "#ddd2c8"
OUT_L = "#d7ecd9"
INK, INK2, GREY, CELL, BAND, LINE = "#262421", "#5f5a54", "#9c968e", "#ebe8e4", "#e6e3df", "#cfcac3"

plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
                     "pdf.fonttype": 42, "svg.fonttype": "none", "mathtext.default": "regular"})
MM = 1 / 25.4
W, H = 180, 182


# ───────────────────────── primitives ─────────────────────────
def T(ax, x, y, s, size=5.6, c=INK, w="normal", ha="center", va="center", rot=0, style="normal", z=6):
    return ax.text(x, y, s, fontsize=size, color=c, fontweight=w, ha=ha, va=va, rotation=rot,
                   fontstyle=style, zorder=z, rotation_mode="anchor")


def rbox(ax, x, y, w, h, fc="white", ec=LINE, lw=0.6, r=1.0, z=2, ls="-"):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle=f"round,pad=0,rounding_size={r}", fc=fc, ec=ec, lw=lw,
                                zorder=z, linestyle=ls))


def arrow(ax, p0, p1, c=INK, lw=0.7, ms=5, ls="-", z=3, style="-|>"):
    ax.add_patch(FancyArrowPatch(p0, p1, arrowstyle=style, mutation_scale=ms, color=c, lw=lw, linestyle=ls,
                                 zorder=z, shrinkA=0, shrinkB=0))


def banner(ax, x, y, w, letter, title, h=4.6):
    ax.add_patch(plt.Rectangle((x, y), w, h, fc=BAND, ec="none", zorder=1))
    T(ax, x + w / 2, y + h / 2, title, 7.2, INK, "bold")
    T(ax, x - 2.2, y + h / 2, letter, 11, INK, "bold", ha="right")


def check(ax, x, y, s=1.3, c=INK, lw=1.0):
    ax.plot([x - s, x - s * 0.25, x + s * 1.1], [y, y - s * 0.8, y + s * 0.9], color=c, lw=lw,
            solid_capstyle="round", solid_joinstyle="round", zorder=6)


def trapezoid(ax, x, y, w, hl, hr, label, size=5.6):
    cy = y
    ax.add_patch(Polygon([(x, cy - hl / 2), (x + w, cy - hr / 2), (x + w, cy + hr / 2), (x, cy + hl / 2)],
                         closed=True, fc="#e9e6e2", ec="none", zorder=2))
    T(ax, x + w / 2, cy, label, size, INK, "bold")


def token_row(ax, x, y, n, cell, runs, color, label=None, lsize=5.2, gap=0.25):
    for k in range(n):
        fc = CELL
        for a, b in runs:
            if a <= k < b:
                fc = color
        ax.add_patch(plt.Rectangle((x + k * (cell + gap), y), cell, cell, fc=fc, ec="none", zorder=3))
    if label:
        T(ax, x - 1.2, y + cell / 2, label, lsize, INK, ha="right")


def sheet(ax, x, y, w, h, drop, title, words, z=2):
    """Tilted document sheet (parallelogram) with text lines and coloured entity words."""
    ang = math.degrees(math.atan2(-drop, w))
    for off, a in [(1.6, 0.35), (0.8, 0.6)]:      # stacked pages behind
        pts = [(x - off, y + off), (x + w - off, y - drop + off), (x + w - off, y + h - drop + off), (x - off, y + h + off)]
        ax.add_patch(Polygon(pts, closed=True, fc="white", ec=GREY, lw=0.5, alpha=a, zorder=z))
    pts = [(x, y), (x + w, y - drop), (x + w, y + h - drop), (x, y + h)]
    ax.add_patch(Polygon(pts, closed=True, fc="#fbfaf8", ec=INK2, lw=0.7, zorder=z + 1))
    T(ax, x + w / 2, y + h - drop / 2 + 2.6, title, 6.6, INK, "bold", rot=ang)
    nlines = 7
    for i in range(nlines):
        fy = 0.12 + i * 0.12
        x0, x1 = x + 1.6, x + w - 1.6
        y0 = y + h * fy - drop * (1.6 / w)
        y1 = y + h * fy - drop * ((w - 1.6) / w)
        ax.plot([x0, x1], [y0, y1], color="#dedad5", lw=1.1, zorder=z + 2, solid_capstyle="round")
    for (word, col, fy, fx) in words:
        px = x + w * fx; py = y + h * fy - drop * fx
        T(ax, px, py, word, 5.8, col, "bold", rot=ang, z=z + 4,
          ha="center").set_bbox(dict(boxstyle="square,pad=0.12", fc="#fbfaf8", ec="none"))


def mini_axes(fig, x, y, w, h):
    a = fig.add_axes([x / W, y / H, w / W, h / H])
    a.set_xticks([]); a.set_yticks([])
    for s in a.spines.values():
        s.set_visible(False)
    a.patch.set_alpha(0)
    return a


# ───────────────────────── figure ─────────────────────────
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="figures")
    ap.add_argument("--papers", default="121,852")
    a = ap.parse_args()
    fig = plt.figure(figsize=(W * MM, H * MM))
    ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, W); ax.set_ylim(0, H); ax.axis("off")

    # ── a  retrieval ─────────────────────────────────────────
    banner(ax, 6, H - 6.5, 64, "a", "1. Literature retrieval")
    sheets = [("PubMed", [("EGFR", GENE, 0.78, 0.38), ("T790M", ALT, 0.54, 0.6), ("gefitinib", DRUG, 0.30, 0.45)]),
              ("PubTator3", [("NSCLC", CANC, 0.80, 0.55), ("EGFR", GENE, 0.56, 0.38), ("resistance", CUE, 0.32, 0.55)]),
              ("Europe PMC", [("mutation", CUE, 0.80, 0.45), ("gefitinib", DRUG, 0.56, 0.55), ("ERBB2", GENE, 0.32, 0.5)])]
    for k, (ttl, words) in enumerate(sheets):
        sheet(ax, 9 + k * 20.5, H - 37, 16.5, 22, 3.2, ttl, words, z=2 + k * 6)
    rbox(ax, 13, H - 45.2, 52, 4.4, fc="#8f8983", ec="none", r=2.2, z=3)
    T(ax, 39, H - 43, f"{a.papers} abstracts · 2005–2025 · sharded", 5.8, "white", "bold")

    # ── b  normalisation ─────────────────────────────────────
    yb = H - 54
    banner(ax, 6, yb, 64, "b", "2. Entity normalisation")
    cards = [("HGNC aliases", [("HER2", 0), ("NEU", 0), ("ERBB2", 1)], GENE),
             ("ChEMBL", [("Iressa", 0), ("ZD1839", 0), ("gefitinib", 1)], DRUG),
             ("Cancer types", [("lung adeno.", 0), ("non-small cell", 0), ("NSCLC", 1)], CANC)]
    for k, (ttl, items, col) in enumerate(cards):
        x0 = 8 + k * 21.2; y0 = yb - 21
        ax.add_patch(Polygon([(x0 + 2.2, y0 + 18), (x0 + 20, y0 + 18), (x0 + 17.8, y0), (x0, y0)], closed=True,
                             fc="white", ec=INK2, lw=0.6, zorder=2))
        T(ax, x0 + 10.6, y0 + 15.2, ttl, 5.6, INK, "bold")
        for j, (nm, canon) in enumerate(items):
            yy = y0 + 10.8 - j * 4.0
            ax.add_patch(Circle((x0 + 3.4, yy), 0.95, fc=col if canon else "white", ec=col if canon else INK2,
                                lw=0.6, zorder=4))
            T(ax, x0 + 5.2, yy, nm, 5.2, INK if canon else INK2, "bold" if canon else "normal", ha="left")
        arrow(ax, (x0 + 17.0, y0 + 10.8), (x0 + 17.0, y0 + 3.5), c=col, lw=0.7, ms=4)
    T(ax, 38, yb - 24.8, "44,597 genes · 2,305 drugs · 20,823 synonyms", 5.4, GENE, "bold")

    # ── c  sentence annotation ───────────────────────────────
    yc = yb - 32
    banner(ax, 6, yc, 64, "c", "3.1 Sentence annotation")
    rows = [("Gene", [(1, 2)], GENE_L), ("Alteration", [(2, 3)], ALT_L), ("Drug", [(7, 8)], DRUG_L),
            ("Cancer", [(9, 10)], CANC_L), ("Evidence cue", [(4, 6)], CUE_L)]
    toks = ["The", "EGFR", "T790M", "mutation", "confers", "resistance", "to", "gefitinib", "in", "NSCLC"]
    cell, gap, gx = 3.0, 0.3, 26
    for j, (lab, runs, col) in enumerate(rows):
        token_row(ax, gx, yc - 5.6 - j * 3.6, len(toks), cell, runs, col, lab, gap=gap)
    for k, tk in enumerate(toks):
        T(ax, gx + k * (cell + gap) + cell / 2 + 0.8, yc - 20.6, tk, 4.4, INK2, rot=40, ha="right")

    # ── d  extraction (big panel) ────────────────────────────
    xd, wd = 80, 98
    banner(ax, xd, H - 6.5, wd, "d", "3.2 Evidence extraction and classification")
    ys = H - 14
    sent = [("“The ", INK), ("EGFR ", GENE), ("T790M ", ALT), ("mutation confers resistance to ", INK),
            ("gefitinib", DRUG), (" in ", INK), ("NSCLC", CANC), (".”", INK)]
    fig.canvas.draw(); rr = fig.canvas.get_renderer(); inv = ax.transData.inverted()
    widths = []
    for s, c in sent:
        tt = ax.text(0, 0, s, fontsize=7.2, fontweight="bold" if c != INK else "normal")
        bb = tt.get_window_extent(rr); widths.append(inv.transform([[bb.x1, 0]])[0][0] - inv.transform([[bb.x0, 0]])[0][0])
        tt.remove()
    x = xd + wd / 2 - sum(widths) / 2
    for (s, c), wdt in zip(sent, widths):
        T(ax, x, ys, s, 7.2, c, "bold" if c != INK else "normal", ha="left", style="italic" if c == INK else "normal")
        x += wdt

    # upper branch: spans → pairing → pairs → resistance tier → record
    yu = H - 36
    T(ax, xd + 1.2, yu + 1.2, "Entity spans", 6.0, INK, "bold", rot=90)
    for j, (lab, runs, col) in enumerate(rows[:4]):
        token_row(ax, xd + 17, yu + 6.6 - j * 4.2, 8, 2.6, [(r[0] - 1, r[1] - 1) for r in runs] if lab != "Drug"
                  else [(5, 7)], col.replace(col, {"Gene": GENE_L, "Alteration": ALT_L, "Drug": DRUG_L,
                                                   "Cancer": CANC_L}[lab]), lab, lsize=5.0, gap=0.22)
    ax.plot([xd + 5.0, xd + 4.2, xd + 4.2, xd + 5.0], [yu + 9.8, yu + 9.8, yu - 7.4, yu - 7.4], color=INK, lw=0.6)
    trapezoid(ax, xd + 40.5, yu + 1.2, 9.5, 20, 9, "Same-\nsentence\npairing", 5.0)
    pairs = [("EGFR", GENE, GENE_L, "T790M", ALT, ALT_L), ("EGFR", GENE, GENE_L, "gefitinib", DRUG, DRUG_L),
             ("T790M", ALT, ALT_L, "gefitinib", DRUG, DRUG_L), ("gefitinib", DRUG, DRUG_L, "NSCLC", CANC, CANC_L)]
    px = xd + 51.5
    for j, (l1, c1, f1, l2, c2, f2) in enumerate(pairs):
        yy = yu + 9.2 - j * 5.4
        rbox(ax, px, yy - 1.6, 7.4, 3.2, fc=f1, ec=c1, lw=0.6, r=0.8, z=3); T(ax, px + 3.7, yy, l1, 4.3, INK, "bold")
        ax.plot([px + 7.4, px + 9.0], [yy, yy], color=INK, lw=0.6, zorder=2)
        rbox(ax, px + 9.0, yy - 1.6, 7.4, 3.2, fc=f2, ec=c2, lw=0.6, r=0.8, z=3); T(ax, px + 12.7, yy, l2, 4.3, INK, "bold")
    ax.plot([px + 17.0, px + 17.7, px + 17.7, px + 17.0], [yu + 11.4, yu + 11.4, yu - 9.8, yu - 9.8], color=INK, lw=0.6)
    T(ax, px + 21.3, yu + 4.0, "resistance\ntier", 3.9, INK, "bold")

    # record card
    cx, cw = xd + 76.2, 21.8
    cy0, ch = yu - 13, 27
    rbox(ax, cx, cy0, cw, ch, fc="white", ec=INK2, lw=0.7, r=1.2, z=3)
    rec = [("Gene", "EGFR", GENE), ("Alteration", "T790M", ALT), ("Drug", "gefitinib", DRUG),
           ("Cancer", "NSCLC", CANC), ("Evidence", "resistance", INK)]
    for j, (k_, v, c) in enumerate(rec):
        yy = cy0 + ch - 3.4 - j * 3.9
        T(ax, cx + 1.2, yy, k_ + ":", 4.5, INK2, ha="left"); T(ax, cx + 10.2, yy, v, 4.9, c, "bold", ha="left")
    rbox(ax, cx + 1.2, cy0 + 1.0, cw - 2.4, 3.6, fc=OUT_L, ec="none", r=0.8, z=4)
    T(ax, cx + cw / 2, cy0 + 2.8, "direct resistance", 5.0, INK, "bold")
    arrow(ax, (px + 18.2, yu + 0.8), (cx - 0.3, yu + 0.8), lw=0.7)

    # lower branch: cues → negation/speculation → checks → verifier
    yl = H - 66
    T(ax, xd + 1.2, yl + 1.2, "Evidence cues", 6.0, INK, "bold", rot=90)
    cues = [("resistance", [(4, 8)]), ("confers", [(3, 5)]), ("refractory", []), ("sensitizes", []), ("no", []), ("not", [])]
    for j, (lab, runs) in enumerate(cues):
        token_row(ax, xd + 17, yl + 9.8 - j * 3.95, 8, 2.6, runs, CUE_L, lab, lsize=5.0, gap=0.22)
    ax.plot([xd + 5.0, xd + 4.2, xd + 4.2, xd + 5.0], [yl + 13.2, yl + 13.2, yl - 10.6, yl - 10.6], color=INK, lw=0.6)
    trapezoid(ax, xd + 40.5, yl + 1.2, 9.5, 20, 9, "Negation &\nspeculation", 4.8)
    for j, s_ in enumerate(["no negation", "no speculation"]):
        rbox(ax, px, yl + 3.4 - j * 6.2, 18, 4.4, fc="white", ec=INK2, lw=0.6, r=0.9, z=3)
        T(ax, px + 9, yl + 5.6 - j * 6.2, s_, 5.2, INK)
    vx = cx
    rbox(ax, vx, yl - 4.0, 18, 10.4, fc="white", ec=INK2, lw=0.6, r=1.0, z=3, ls=(0, (2.5, 1.6)))
    T(ax, vx + 9, yl + 3.6, "Offline verifier", 5.0, INK, "bold")
    T(ax, vx + 9, yl + 0.9, "confidence", 4.5, INK2)
    ax.add_patch(plt.Rectangle((vx + 1.8, yl - 2.6), 10.5, 1.5, fc=CELL, ec="none", zorder=4))
    ax.add_patch(plt.Rectangle((vx + 1.8, yl - 2.6), 8.6, 1.5, fc=GENE, ec="none", zorder=5))
    T(ax, vx + 13.2, yl - 1.85, "0.82", 4.4, INK2, ha="left")
    arrow(ax, (px + 18.4, yl + 2.5), (vx - 0.3, yl + 1.5), lw=0.7)
    arrow(ax, (vx + 4, yl + 6.5), (vx + 4, cy0 - 0.3), lw=0.7, ls=(0, (2, 1.4)))

    # supporting publication
    sx, sy = cx - 1.2, yl - 20.5
    rbox(ax, sx, sy, 23, 13.5, fc="white", ec=INK2, lw=0.6, r=1.0, z=3)
    T(ax, sx + 11.5, sy + 11.4, "Supporting sentence", 5.0, INK, "bold")
    ax.add_patch(Polygon([(sx + 1.6, sy + 1.6), (sx + 7.2, sy + 1.6), (sx + 7.2, sy + 7.8), (sx + 5.6, sy + 9.4),
                          (sx + 1.6, sy + 9.4)], closed=True, fc="white", ec=INK2, lw=0.5, zorder=4))
    for k in range(4):
        ax.plot([sx + 2.4, sx + 6.4], [sy + 7.6 - k * 1.5, sy + 7.6 - k * 1.5], color=LINE, lw=0.8, zorder=5)
    T(ax, sx + 8.6, sy + 7.2, "PMID", 4.9, INK2, ha="left"); T(ax, sx + 8.6, sy + 4.6, "year", 4.9, INK2, ha="left")
    T(ax, sx + 8.6, sy + 2.0, "section", 4.9, INK2, ha="left")
    arrow(ax, (cx + cw - 2.5, cy0 - 0.3), (cx + cw - 2.5, sy + 13.8), lw=0.7)

    # legend
    lgy = yl - 25.2
    rbox(ax, xd + 2, lgy - 2.8, 66, 5.6, fc="white", ec=LINE, lw=0.6, r=1.2, z=2)
    lx = xd + 4
    for lab, fc in [("Gene", GENE_L), ("Alteration", ALT_L), ("Drug", DRUG_L), ("Cancer", CANC_L), ("Cue", CUE_L),
                    ("Outcome", OUT_L)]:
        ax.add_patch(plt.Rectangle((lx, lgy - 1.1), 3.2, 2.2, fc=fc, ec="none", zorder=3))
        T(ax, lx + 4.0, lgy, lab, 5.0, INK, ha="left"); lx += 5.4 + 1.05 * len(lab)

    # ── e  analysis ──────────────────────────────────────────
    ye = 62
    banner(ax, 6, ye, 172, "e", "4. Integration and analysis")
    titles = ["Temporal trends", "Contradictions", "Trial linkage", "Knowledge graph", "Link prediction",
              "Patient MAF", "Drug ranking", "HTML / Excel"]
    pw, pg, ph = 19.6, 1.3, 20.5
    rng = np.random.default_rng(3)
    for k, ttl in enumerate(titles):
        x0 = 7 + k * (pw + pg); y0 = ye - 4.2 - ph
        ax.add_patch(plt.Rectangle((x0, y0), pw, ph, fc="#f6f4f1", ec="none", zorder=1))
        T(ax, x0 + pw / 2, ye - 2.3, ttl, 5.6, INK, "bold")
        m = mini_axes(fig, x0 + 1.8, y0 + 1.8, pw - 3.6, ph - 3.6)
        if k == 0:
            yrs = np.arange(2006, 2026, 2)
            for c, base in [(GENE, 1.0), (DRUG, 0.6), (CANC, 0.3)]:
                m.plot(yrs, base * np.exp((yrs - 2006) / 9), "-o", color=c, ms=1.6, lw=0.9)
            m.spines["left"].set_visible(True); m.spines["bottom"].set_visible(True)
            for s in ("left", "bottom"):
                m.spines[s].set_color(INK2); m.spines[s].set_linewidth(0.5)
            m.set_xticks([2006, 2015, 2024]); m.tick_params(labelsize=3.6, length=1, pad=0.6, colors=INK2)
        elif k == 1:
            m.set_xlim(0, 10); m.set_ylim(0, 10)
            m.add_patch(FancyBboxPatch((2.2, 6.6), 5.6, 2.2, boxstyle="round,pad=0,rounding_size=0.6", fc=GENE_L, ec=GENE, lw=0.6))
            m.text(5, 7.7, "efficacy", ha="center", va="center", fontsize=4.8)
            m.add_patch(FancyBboxPatch((2.2, 1.4), 5.6, 2.2, boxstyle="round,pad=0,rounding_size=0.6", fc=DRUG_L, ec=DRUG, lw=0.6))
            m.text(5, 2.5, "resistance", ha="center", va="center", fontsize=4.8)
            m.add_patch(FancyArrowPatch((1.8, 6.4), (1.8, 3.8), connectionstyle="arc3,rad=0.5", arrowstyle="-|>",
                                        mutation_scale=5, color=GENE, lw=0.9))
            m.add_patch(FancyArrowPatch((8.2, 3.8), (8.2, 6.4), connectionstyle="arc3,rad=0.5", arrowstyle="-|>",
                                        mutation_scale=5, color=DRUG, lw=0.9))
            m.text(5, 5.1, "≥3 papers each", ha="center", va="center", fontsize=3.8, color=INK2)
        elif k == 2:
            m.set_xlim(0, 10); m.set_ylim(0, 10)
            m.add_patch(FancyBboxPatch((1.2, 7.2), 7.6, 2.0, boxstyle="round,pad=0,rounding_size=0.4", fc="white", ec=INK2, lw=0.5))
            m.text(5, 8.2, "ClinicalTrials.gov", ha="center", va="center", fontsize=4.2, style="italic")
            m.plot([5, 5], [7.2, 5.6], color=INK2, lw=0.5); m.plot([1.8, 8.2], [5.6, 5.6], color=INK2, lw=0.5)
            for i, (lab, fc) in enumerate([("Ph I", CELL), ("Ph II", CELL), ("Ph III", OUT_L)]):
                xx = 0.5 + i * 3.2
                m.plot([xx + 1.3, xx + 1.3], [5.6, 4.6], color=INK2, lw=0.5)
                m.add_patch(FancyBboxPatch((xx, 2.9), 2.7, 1.7, boxstyle="round,pad=0,rounding_size=0.3", fc=fc, ec=INK2, lw=0.4))
                m.text(xx + 1.35, 3.75, lab, ha="center", va="center", fontsize=3.8)
            m.text(5, 1.3, "⚠ terminated share", ha="center", va="center", fontsize=3.8, color=DRUG)
        elif k == 3:
            m.set_xlim(0, 10); m.set_ylim(0, 10)
            nodes = {"EGFR": (5, 5.0, GENE_L), "T790M": (6.6, 8.7, ALT_L), "gefitinib": (8.1, 5.6, DRUG_L),
                     "NSCLC": (7.3, 1.6, CANC_L), "osimertinib": (2.5, 1.9, DRUG_L), "resistance": (2.5, 8.1, CUE_L)}
            for n_ in ["T790M", "gefitinib", "NSCLC", "osimertinib", "resistance"]:
                m.plot([nodes["EGFR"][0], nodes[n_][0]], [nodes["EGFR"][1], nodes[n_][1]], color=GREY, lw=0.6, zorder=1)
            for n_, (xx, yy, fc) in nodes.items():
                m.add_patch(Ellipse((xx, yy), 1.6 + 0.36 * len(n_), 2.0, fc=fc, ec=INK2, lw=0.4, zorder=2))
                m.text(xx, yy, n_, ha="center", va="center", fontsize=3.1 if len(n_) > 6 else 3.7, zorder=3)
        elif k == 4:
            fpr = np.linspace(0, 1, 50)
            m.plot(fpr, fpr ** 0.25, color=GENE, lw=1.0); m.plot(fpr, fpr ** 0.55, color=CANC, lw=0.8)
            m.plot([0, 1], [0, 1], ls=":", color=GREY, lw=0.6)
            m.spines["left"].set_visible(True); m.spines["bottom"].set_visible(True)
            for s in ("left", "bottom"):
                m.spines[s].set_color(INK2); m.spines[s].set_linewidth(0.5)
            m.set_xlabel("FPR", fontsize=3.8, labelpad=0.5); m.set_ylabel("TPR", fontsize=3.8, labelpad=0.5)
        elif k == 5:
            genes = ["EGFR", "KRAS", "TP53", "PIK3CA", "BRAF"]
            grid = rng.random((5, 7)) > 0.72
            grid[0, 1] = grid[1, 3] = grid[2, 0] = grid[2, 5] = grid[3, 4] = True
            m.imshow(np.where(grid, 1, 0), cmap=matplotlib.colors.ListedColormap([OUT_L, GENE]), aspect="auto")
            m.set_yticks(range(5)); m.set_yticklabels(genes, fontsize=3.6, style="italic")
            m.tick_params(length=0, pad=0.8)
            for xg in np.arange(-0.5, 7, 1):
                m.axvline(xg, color="white", lw=0.6)
            for yg in np.arange(-0.5, 5, 1):
                m.axhline(yg, color="white", lw=0.6)
            m.set_xlabel("patients", fontsize=3.8, labelpad=0.8)
        elif k == 6:
            drugs = ["osimertinib", "erlotinib", "afatinib", "cetuximab"]
            vals = [0.9, 0.62, 0.48, -0.55]
            y_ = np.arange(len(drugs))[::-1]
            m.barh(y_, vals, color=[GENE if v > 0 else DRUG for v in vals], height=0.62)
            m.axvline(0, color=INK2, lw=0.5)
            for yy, d_, v in zip(y_, drugs, vals):
                m.text(-0.05 if v > 0 else 0.05, yy, d_, ha="right" if v > 0 else "left", va="center", fontsize=3.7)
            m.text(-0.55, -0.95, "⚠ resistance", ha="center", fontsize=3.6, color=DRUG)
            m.set_xlim(-1.0, 1.0); m.set_ylim(-1.4, len(drugs) - 0.4)
        elif k == 7:
            m.set_xlim(0, 10); m.set_ylim(0, 10)
            m.add_patch(Polygon([(1.2, 0.8), (6.6, 0.8), (6.6, 8.0), (5.0, 9.4), (1.2, 9.4)], closed=True, fc="white", ec=INK2, lw=0.5))
            for j, (fc, ww) in enumerate([(LINE, 4.4), (GENE_L, 3.2), (LINE, 4.4), (DRUG_L, 2.6), (LINE, 3.8), (CANC_L, 3.0)]):
                m.add_patch(plt.Rectangle((1.8, 7.6 - j * 1.15), ww, 0.55, fc=fc, ec="none"))
            m.add_patch(plt.Rectangle((5.2, 0.4), 4.0, 4.6, fc="white", ec=INK2, lw=0.5))
            for r_ in range(4):
                for c_ in range(3):
                    m.add_patch(plt.Rectangle((5.5 + c_ * 1.25, 0.8 + r_ * 1.0), 1.0, 0.7,
                                              fc=OUT_L if r_ == 3 else CELL, ec="none"))

    # ── f  capability table ──────────────────────────────────
    yf = 33
    T(ax, 3.8, yf + 0.6, "f", 11, INK, "bold", ha="right")
    cols = ["Retrieval", "Normali-\nsation", "Sentence\nextraction", "Direction &\nresistance", "Contra-\ndictions",
            "Temporal\ntrends", "Trial\nlinkage", "Knowledge\ngraph", "Patient\nranking", "HTML /\nExcel"]
    rows_f = [("Literature query", [1, 1, 1, 1, 1, 1, 1, 1, 0, 1]),
              (f"Corpus-scale run ({a.papers} papers)", [1, 1, 1, 1, 1, 1, 1, 1, 0, 1]),
              ("Patient MAF mode", [1, 1, 1, 1, 0, 0, 1, 0, 1, 1])]
    x_lab, x_c0 = 6, 56
    cw_ = (W - 3 - x_c0) / len(cols)
    ax.plot([5, W - 2], [yf + 2.6, yf + 2.6], color=INK, lw=0.8)
    for j, c in enumerate(cols):
        T(ax, x_c0 + (j + 0.5) * cw_, yf - 1.8, c, 5.4, INK, "bold")
    ax.plot([5, W - 2], [yf - 5.6, yf - 5.6], color=INK, lw=0.5)
    for i, (lab, vals) in enumerate(rows_f):
        yy = yf - 10.2 - i * 7.2
        ax.add_patch(plt.Rectangle((5, yy - 2.9), W - 7, 5.8, fc="#f3f1ee" if i % 2 == 0 else "white", ec="none", zorder=1))
        T(ax, x_c0 - 2, yy, lab, 6.2, INK, "bold", ha="right")
        for j, v in enumerate(vals):
            if v:
                check(ax, x_c0 + (j + 0.5) * cw_, yy, s=1.25, c=GENE, lw=1.1)
    ax.plot([5, W - 2], [yf - 29.2, yf - 29.2], color=INK, lw=0.8)

    out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
    for ext in ("pdf", "svg", "png"):
        fig.savefig(out / f"Fig1_megaMine_overview.{ext}", dpi=300 if ext == "png" else None)
    print(f"🖼  {out / 'Fig1_megaMine_overview'}.pdf/.svg/.png")


if __name__ == "__main__":
    main()
