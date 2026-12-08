"""
B7 — Knowledge-graph analysis: structure, resistance/contradiction subnetworks, and
temporal link prediction (machine learning on the megaMine evidence network).

The graph is built directly from megaMine's evidence rows (gene–drug–cancer, with year,
evidence type and refined resistance), so it reflects exactly what megaMine extracted.

  1. Structure     nodes/edges per type, degree distribution, hubs, communities (Louvain)
  2. Resistance    gene–drug edges with direct resistance evidence; contradiction edges
                   (≥ --min-each efficacy AND resistance papers, minority ≥ --minority)
  3. Prediction    TEMPORAL link prediction. Graph built only from papers published before
                   --split-year; task: rank gene–drug pairs not yet linked by how likely they
                   are to appear as a new relation in papers from --split-year onwards.
                   - topological scores (shared cancers, 3-step paths, preferential attachment,
                     resource allocation) evaluated directly
                   - a logistic-regression model on those features, trained on an EARLIER
                     window (graph < split-W, labels split-W..split-1) and tested once on the
                     later window, so the test period is never seen during training
                   Metrics: AUROC and average precision, bootstrap 95% CI; random baseline.

Usage: python benchmarks/b7_knowledge_graph.py --reports benchmark_results/b0_cases/*_report.xlsx \
           --split-year 2021 --out benchmark_results/b7_kg
"""
from __future__ import annotations

import argparse
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
import networkx as nx

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import RNG_SEED, load_rows, norm_drug, norm_gene, write_summary

# palette shared with make_figures.py (validated: no blue/red/orange; CVD-safe trio)
C_EFF, C_RES, C_CON = "#00968a", "#c08a12", "#7d56ad"   # efficacy (teal) / resistance (ochre) / contradiction (plum)
C_GENE, C_DRUG, C_CANCER = "#3d3a36", "#ffffff", "#7d56ad"  # nodes are neutral so the edges carry the colour
C_INK, C_GREY, C_GRID = "#262421", "#9c968e", "#ebe8e3"


# ───────────────────────── evidence rows -> tidy table ─────────────────────────
def tidy(rows: pd.DataFrame) -> pd.DataFrame:
    if "drug_nontherapeutic" in rows.columns:            # B6 clean evidence: drop flagged non-drugs
        rows = rows[~rows["drug_nontherapeutic"].astype(str).str.lower().isin({"true", "1", "yes"})]
    cc = next(c for c in ("cancer_clean", "canonical_cancer_type", "cancer_type") if c in rows.columns)
    d = pd.DataFrame({
        "pmid": rows["pmid"].astype(str),
        "year": pd.to_numeric(rows.get("year"), errors="coerce"),
        "gene": rows["biomarker"].map(norm_gene),
        "drug": rows["drug_primary"].map(norm_drug),
        "cancer": rows[cc].fillna("").astype(str).str.strip(),
        "efficacy": rows.get("evidence_type", pd.Series("", index=rows.index)).astype(str).str.lower().eq("efficacy"),
        "resistance": rows.get("resistance_evidence", pd.Series("", index=rows.index)).astype(str).str.lower().eq("yes"),
    })
    d = d[(d.gene != "") & (d.drug != "") & d.year.notna()]
    d = d[~d.gene.isin({"NAN", "NONE"}) & ~d.drug.isin({"nan", "none"})]
    d["year"] = d.year.astype(int)
    return d.drop_duplicates()


def build_graph(d: pd.DataFrame) -> nx.Graph:
    """Tripartite graph: gene — drug (evidence edges), gene — cancer, drug — cancer."""
    G = nx.Graph()
    k = ["gene", "drug"]                                   # vectorised (fast on the 121k-paper corpus)
    gd = d.groupby(k).agg(papers=("pmid", "nunique"), first=("year", "min"))
    gd["eff"] = d[d.efficacy].groupby(k).pmid.nunique()
    gd["res"] = d[d.resistance].groupby(k).pmid.nunique()
    gd = gd.fillna({"eff": 0, "res": 0}).astype({"eff": int, "res": int}).reset_index()
    for r in gd.itertuples():
        G.add_node(("G", r.gene), kind="gene", label=r.gene)
        G.add_node(("D", r.drug), kind="drug", label=r.drug)
        G.add_edge(("G", r.gene), ("D", r.drug), kind="gene_drug", papers=r.papers, eff=r.eff, res=r.res, first=r.first)
    dc = d[d.cancer != ""]
    for (g, c), n in dc.groupby(["gene", "cancer"]).pmid.nunique().items():
        G.add_node(("C", c), kind="cancer", label=c)
        G.add_edge(("G", g), ("C", c), kind="gene_cancer", papers=n)
    for (dr, c), n in dc.groupby(["drug", "cancer"]).pmid.nunique().items():
        G.add_node(("C", c), kind="cancer", label=c)
        G.add_edge(("D", dr), ("C", c), kind="drug_cancer", papers=n)
    return G


def gene_drug_edges(G):
    return [(u, v, a) for u, v, a in G.edges(data=True) if a["kind"] == "gene_drug"]


# ───────────────────────── link prediction ─────────────────────────
def features(G: nx.Graph, pairs) -> np.ndarray:
    """Topological features for (gene, drug) node pairs — no text, graph only."""
    deg_gd = {n: sum(1 for m in G[n] if G[n][m]["kind"] == "gene_drug") for n in G}
    # gene–drug'–gene'–drug path counts via sparse matrices: P3 = A·Aᵀ·A (A = gene × drug adjacency)
    from scipy import sparse
    gi = {n: i for i, n in enumerate(n for n in G if n[0] == "G")}
    di = {n: i for i, n in enumerate(n for n in G if n[0] == "D")}
    e = [(gi[u], di[v]) if u[0] == "G" else (gi[v], di[u]) for u, v, a_ in G.edges(data=True) if a_["kind"] == "gene_drug"]
    A = sparse.csr_matrix((np.ones(len(e)), ([x for x, _ in e], [y for _, y in e])), shape=(len(gi), len(di)))
    P3 = np.asarray((A @ A.T @ A).todense())                # gene × drug path counts (dense lookup, fast)
    out = []
    for g, dr in pairs:
        cg = {m for m in G[g] if m[0] == "C"} if g in G else set()
        cd = {m for m in G[dr] if m[0] == "C"} if dr in G else set()
        shared = cg & cd
        ra = sum(1.0 / max(1, G.degree(c)) for c in shared)
        p3 = float(P3[gi[g], di[dr]]) if (g in gi and dr in di) else 0.0
        out.append([len(shared), ra, p3, deg_gd.get(g, 0) * deg_gd.get(dr, 0)])
    X = np.asarray(out, float)
    return X


FEATURE_NAMES = ["shared_cancers", "resource_allocation", "paths_len3", "preferential_attachment"]


def candidates(G: nx.Graph, future_pairs: set, neg_ratio: int, rng, sampling: str = "random") -> tuple:
    """Positives = gene–drug pairs (both already in the graph) that first appear in the label window.
    Negatives: 'random'  = uniform over unlinked pairs (standard; favours popularity heuristics);
               'degree'  = genes and drugs drawn in proportion to their degree, so negatives are as
                           'popular' as positives and popularity alone cannot separate them (harder)."""
    genes = [n for n in G if n[0] == "G"]
    drugs = [n for n in G if n[0] == "D"]
    pos = [(g, d) for g, d in future_pairs if g in G and d in G and not G.has_edge(g, d)]
    ok = lambda g, d: not G.has_edge(g, d) and (g, d) not in future_pairs
    allneg = [(g, d) for g in genes for d in drugs if ok(g, d)]
    k = min(len(allneg), max(1, neg_ratio * len(pos)))
    if sampling == "degree" and allneg:
        gdeg = lambda n: sum(1 for m in G[n] if m[0] in "GD")
        pg = np.array([gdeg(g) + 1.0 for g in genes]); pg /= pg.sum()
        pd_ = np.array([gdeg(d) + 1.0 for d in drugs]); pd_ /= pd_.sum()
        neg, seen, tries = [], set(), 0
        while len(neg) < k and tries < 200 * k:          # draw in batches (one weighted draw per pair was very slow)
            m = 20000
            gs_ = rng.choice(len(genes), size=m, p=pg); ds_ = rng.choice(len(drugs), size=m, p=pd_)
            for gi_, di_ in zip(gs_, ds_):
                tries += 1
                g, d = genes[gi_], drugs[di_]
                if (g, d) not in seen and ok(g, d):
                    seen.add((g, d)); neg.append((g, d))
                    if len(neg) >= k:
                        break
        return pos, neg
    neg = [allneg[i] for i in rng.choice(len(allneg), k, replace=False)] if allneg else []
    return pos, neg


def auroc(y, s):
    y, s = np.asarray(y, bool), np.asarray(s, float)
    if y.all() or (~y).all():
        return np.nan
    from scipy.stats import rankdata
    ranks = rankdata(s, method="average")        # average ranks for ties (same result, O(n log n))
    n1, n0 = y.sum(), (~y).sum()
    return (ranks[y].sum() - n1 * (n1 + 1) / 2) / (n1 * n0)


def _rank_desc(s):
    """Descending order with RANDOM tie-breaking (stable sort would favour whatever was listed first)."""
    s = np.asarray(s, float)
    perm = np.random.default_rng(RNG_SEED + 7).permutation(len(s))
    return perm[np.argsort(-s[perm], kind="mergesort")]


def avg_precision(y, s):
    y = np.asarray(y, bool)[_rank_desc(s)]
    if y.sum() == 0:
        return np.nan
    hits = np.cumsum(y); prec = hits / np.arange(1, len(y) + 1)
    return float((prec * y).sum() / y.sum())


def boot(metric, y, s, n=1000, seed=RNG_SEED):
    rng = np.random.default_rng(seed); y, s = np.asarray(y), np.asarray(s)
    vals = [metric(y[i], s[i]) for i in (rng.integers(0, len(y), len(y)) for _ in range(n))]
    vals = [v for v in vals if v == v]
    return metric(y, s), (np.quantile(vals, .025) if vals else np.nan), (np.quantile(vals, .975) if vals else np.nan)


def fit_logreg(X, y, l2=1.0, iters=3000, lr=0.1):
    """Plain L2 logistic regression (numpy; no extra dependency). Features standardized."""
    mu, sd = X.mean(0), X.std(0) + 1e-9
    Z = np.c_[np.ones(len(X)), (np.log1p(X) - np.log1p(mu)) / (np.log1p(X).std(0) + 1e-9)]
    w = np.zeros(Z.shape[1]); y = np.asarray(y, float)
    for _ in range(iters):
        p = 1 / (1 + np.exp(-Z @ w))
        g = Z.T @ (p - y) / len(y) + l2 * np.r_[0, w[1:]] / len(y)
        w -= lr * g
    lx_mu, lx_sd = np.log1p(mu), (np.log1p(X).std(0) + 1e-9)
    return lambda Xn: 1 / (1 + np.exp(-(np.c_[np.ones(len(Xn)), (np.log1p(Xn) - lx_mu) / lx_sd] @ w))), w


def link_prediction(d: pd.DataFrame, split: int, window: int, neg_ratio: int, sampling: str = "random"):
    rng = np.random.default_rng(RNG_SEED)
    pairs_in = lambda lo, hi: {(("G", g), ("D", dr)) for g, dr in d[(d.year >= lo) & (d.year < hi)][["gene", "drug"]].itertuples(index=False)}
    # training task: graph < split-window, labels = new links in [split-window, split)
    Gtr = build_graph(d[d.year < split - window])
    ptr, ntr = candidates(Gtr, pairs_in(split - window, split), neg_ratio, rng, sampling)
    # test task: graph < split, labels = new links in [split, max]
    Gte = build_graph(d[d.year < split])
    pte, nte = candidates(Gte, pairs_in(split, 10 ** 4), neg_ratio, rng, sampling)
    print(f"   [{sampling}] train {len(ptr):,} new links + {len(ntr):,} negatives; test {len(pte):,} + {len(nte):,}", flush=True)
    if not ptr or not pte:
        return None
    Xtr = features(Gtr, ptr + ntr); ytr = np.r_[np.ones(len(ptr)), np.zeros(len(ntr))]
    Xte = features(Gte, pte + nte); yte = np.r_[np.ones(len(pte)), np.zeros(len(nte))]
    model, w = fit_logreg(Xtr, ytr)
    scores = {name: Xte[:, i] for i, name in enumerate(FEATURE_NAMES)}
    scores["logistic regression (all features)"] = model(Xte)
    scores["random"] = rng.random(len(yte))
    res, curves = [], {}
    for name, s in scores.items():
        a, alo, ahi = boot(auroc, yte, s); p, plo, phi = boot(avg_precision, yte, s)
        res.append({"method": name, "AUROC": a, "AUROC_lo": alo, "AUROC_hi": ahi,
                    "avg_precision": p, "AP_lo": plo, "AP_hi": phi})
        yy = yte[_rank_desc(s)].astype(bool)
        tpr = np.r_[0, np.cumsum(yy) / yy.sum()]; fpr = np.r_[0, np.cumsum(~yy) / (~yy).sum()]
        curves[name] = (fpr, tpr)
    top = pd.DataFrame(pte + nte, columns=["gene", "drug"]).assign(
        score=scores["logistic regression (all features)"], became_real=yte.astype(bool))
    top["gene"] = top.gene.map(lambda n: n[1]); top["drug"] = top.drug.map(lambda n: n[1])
    meta = {"train_graph_years": f"< {split - window}", "train_labels": f"{split - window}–{split - 1}",
            "test_graph_years": f"< {split}", "test_labels": f"{split}+",
            "negatives": sampling, "train_pos": len(ptr), "train_neg": len(ntr), "test_pos": len(pte), "test_neg": len(nte),
            "coef": dict(zip(["intercept"] + FEATURE_NAMES, np.round(w, 3)))}
    return pd.DataFrame(res), curves, top.sort_values("score", ascending=False), meta


# ───────────────────────── figure ─────────────────────────
def figure(G, d, lp, out: Path, min_each: int, minority: float, top_n: int, lp2=None):
    import matplotlib; matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
                         "font.size": 7, "axes.spines.top": False, "axes.spines.right": False,
                         "axes.linewidth": 0.6, "axes.edgecolor": "#5f5a54", "xtick.color": "#5f5a54",
                         "ytick.color": "#5f5a54", "axes.labelcolor": C_INK, "text.color": C_INK,
                         "xtick.major.width": 0.6, "ytick.major.width": 0.6, "axes.axisbelow": True,
                         "pdf.fonttype": 42, "svg.fonttype": "none", "legend.frameon": False})
    import matplotlib.patheffects as pe
    from matplotlib.ticker import FuncFormatter, NullFormatter
    fig = plt.figure(figsize=(180 / 25.4, 165 / 25.4))
    gs = fig.add_gridspec(2, 3, height_ratios=[1.4, 1], hspace=0.38, wspace=0.75)

    # a. core evidence network: top genes/drugs by evidence, edges coloured by evidence
    ax = fig.add_subplot(gs[0, :2]); ax.set_axis_off()
    ax.text(-0.04, 1.03, "a", transform=ax.transAxes, fontsize=10, fontweight="bold")
    ax.set_title("     Gene–drug evidence network (most-supported relations)", loc="left", fontsize=7.5, pad=6)
    E = sorted(gene_drug_edges(G), key=lambda e: -e[2]["papers"])[:top_n]
    H = nx.Graph(); H.add_edges_from((u, v, a) for u, v, a in E)
    # isolated gene–drug pairs (2-node components) add a long row of clutter: keep components with ≥3 nodes
    H = H.subgraph(set().union(*[c for c in nx.connected_components(H) if len(c) >= 3])).copy()
    # lay out each connected component separately, then place components side by side (largest first),
    # so disconnected clinical areas do not fly apart or pile on top of each other
    comps = sorted(nx.connected_components(H), key=len, reverse=True)
    pos, xoff = {}, 0.0
    for comp in comps:
        sub = H.subgraph(comp)
        p_ = nx.kamada_kawai_layout(sub) if len(comp) > 2 else nx.spring_layout(sub, seed=RNG_SEED)
        arr = np.array(list(p_.values())); arr -= arr.min(0)
        span = max(arr.max(0).max(), 1e-9); w = 1.0 * np.sqrt(len(comp) / len(comps[0]))
        sx = 1.6 if comp is comps[0] else 1.0          # the big component gets the spare width
        for (n, _), xy in zip(p_.items(), arr):
            pos[n] = (xoff + xy[0] / span * w * sx, xy[1] / span * w)
        xoff += w * sx + 0.25

    def ecolor(a):
        # colour by the dominant evidence (at 121k papers almost every big edge has ≥1 resistance paper,
        # so "any resistance" would paint everything ochre)
        tot = a["eff"] + a["res"]
        if a["eff"] >= min_each and a["res"] >= min_each and min(a["eff"], a["res"]) / max(1, tot) >= minority:
            return C_CON
        return C_RES if a["res"] > a["eff"] else C_EFF
    for u, v, a in H.edges(data=True):
        ax.plot(*zip(pos[u], pos[v]), color=ecolor(a), lw=0.6 + 2.2 * np.log1p(a["papers"]) / np.log1p(E[0][2]["papers"]),
                alpha=0.85, solid_capstyle="round", zorder=1)
    for kind, col, mk in [("G", C_GENE, "o"), ("D", C_DRUG, "s")]:
        ns = [n for n in H if n[0] == kind]
        sz = [10 + 6 * H.degree(n) for n in ns]
        ax.scatter([pos[n][0] for n in ns], [pos[n][1] for n in ns], s=sz, c=col, marker=mk,
                   edgecolors="white" if kind == "G" else C_INK, linewidths=0.8, zorder=2)
    xs = np.array([v[0] for v in pos.values()]); ys = np.array([v[1] for v in pos.values()])
    ax.set_xlim(xs.min() - 0.08, xs.max() + 0.08); ax.set_ylim(ys.min() - 0.35, ys.max() + 0.12)
    # labels: biggest hubs first; each tries nearby offsets and keeps the first that does not overlap
    renderer = fig.canvas.get_renderer()
    from matplotlib.transforms import Bbox
    size = {n: 10 + 6 * H.degree(n) for n in H}
    rad = {n: np.sqrt(size[n]) / 2 * fig.dpi / 72 for n in H}           # marker radius in pixels
    placed, own = [], {}
    for n in H:                                                          # nodes are obstacles for labels
        cx, cy = ax.transData.transform(pos[n])
        own[n] = Bbox([[cx - rad[n], cy - rad[n]], [cx + rad[n], cy + rad[n]]])
        placed.append(own[n])
    hubs = sorted(H, key=lambda n: -H.degree(n))
    for rank, n in enumerate(hubs[:30]):
        r0 = np.sqrt(size[n]) / 2 + 1.5                                  # points
        offsets = [(0, r0), (0, -r0), (r0, 0), (-r0, 0), (r0, r0), (-r0, r0), (r0, -r0), (-r0, -r0),
                   (0, r0 + 7), (0, -r0 - 7), (r0 + 7, 0), (-r0 - 7, 0)]
        best = None
        for dx, dy in offsets:
            kw = dict(xytext=(dx, dy), textcoords="offset points", zorder=4,
                      fontsize=6.4 if rank < 6 else 5.6, fontweight="bold" if rank < 6 else "normal",
                      ha="center" if dx == 0 else ("left" if dx > 0 else "right"),
                      va="bottom" if dy > 0 else ("top" if dy < 0 else "center"),
                      fontstyle="italic" if n[0] == "G" else "normal",
                      path_effects=[pe.withStroke(linewidth=2.2, foreground="white")])
            t = ax.annotate(n[1], pos[n], **kw)
            bb = t.get_window_extent(renderer).expanded(1.04, 1.08)
            hits = sum(bb.overlaps(q) for q in placed if q is not own[n])
            t.remove()
            if best is None or hits < best[0]:
                best = (hits, kw, bb)
            if hits == 0:
                break
        # the biggest hubs are always labelled (on the least crowded side); others only if they fit
        if best[0] == 0 or rank < 6:
            ax.annotate(n[1], pos[n], **best[1]); placed.append(best[2])
    leg = [Line2D([0], [0], marker="o", ls="none", color=C_GENE, ms=5, label="Gene"),
           Line2D([0], [0], marker="s", ls="none", markerfacecolor=C_DRUG, markeredgecolor=C_INK, ms=5, label="Drug"),
           Line2D([0], [0], color=C_EFF, lw=2, label="Mostly efficacy"),
           Line2D([0], [0], color=C_RES, lw=2, label="Mostly resistance"),
           Line2D([0], [0], color=C_CON, lw=2, label="Contested (both ≥%d, minority ≥%d%%)" % (min_each, round(100 * minority)))]
    ax.legend(handles=leg, loc="lower center", fontsize=6, ncol=3, bbox_to_anchor=(0.5, -0.02))

    # b. degree distribution (log–log)
    ax = fig.add_subplot(gs[0, 2]); ax.text(-0.42, 1.03, "b", transform=ax.transAxes, fontsize=10, fontweight="bold")
    ax.set_title("Degree distribution", loc="left", fontsize=7.5)
    for kind, col, lab in [("G", C_GENE, "genes"), ("D", C_DRUG, "drugs")]:
        deg = [sum(1 for m in G[n] if m[0] in "GD") for n in G if n[0] == kind]
        vals, cnt = np.unique(deg, return_counts=True)
        ax.scatter(vals, cnt, s=14, marker="o" if kind == "G" else "s", facecolor=col,
                   edgecolors="white" if kind == "G" else C_INK, linewidths=0.6, label=lab)
    ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xlabel("Gene–drug degree"); ax.set_ylabel("Nodes")
    for axis in (ax.xaxis, ax.yaxis):
        axis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}")); axis.set_minor_formatter(NullFormatter())
    ax.legend(fontsize=6, loc="best", handletextpad=0.2, borderaxespad=0.2); ax.grid(True, color=C_GRID, lw=0.5)

    # c. resistance hubs
    ax = fig.add_subplot(gs[1, 0]); ax.text(-0.55, 1.06, "c", transform=ax.transAxes, fontsize=10, fontweight="bold")
    ax.set_title("Top resistance drugs", loc="left", fontsize=7.5)
    rd = d[d.resistance].groupby("drug").pmid.nunique().sort_values(ascending=False).head(10)[::-1]
    alln = d.groupby("drug").pmid.nunique()
    ax.hlines(range(len(rd)), 0, rd.values, color=C_RES, lw=1.4)
    ax.scatter(rd.values, range(len(rd)), s=26, color=C_RES, zorder=3, edgecolor="white", linewidth=0.8)
    ax.set_yticks(range(len(rd)), rd.index, fontsize=6); ax.set_xlabel("Papers with direct resistance")
    for i, (dr, v) in enumerate(rd.items()):
        ax.text(v + rd.max() * 0.04, i, f"{v} ({100 * v / alln[dr]:.0f}%)", va="center", fontsize=5.6, color=C_INK)
    ax.set_xlim(0, rd.max() * 1.45); ax.grid(axis="y", visible=False)

    # d, e. temporal link prediction
    if lp is not None:
        res, curves, top, meta = lp
        ax = fig.add_subplot(gs[1, 1]); ax.text(-0.42, 1.06, "d", transform=ax.transAxes, fontsize=10, fontweight="bold")
        ax.set_title(f"New relations, {meta['test_labels']}" + ("\n(degree-matched)" if meta.get("negatives") == "degree" else ""),
                     loc="left", fontsize=7.5)
        style = {"logistic regression (all features)": (C_INK, 1.8, "-"), "shared_cancers": (C_CON, 1, "-"),
                 "paths_len3": (C_EFF, 1, "-"), "preferential_attachment": (C_RES, 1, "-"),
                 "resource_allocation": (C_GREY, 1, "-."), "random": (C_GREY, 1, ":")}
        for name, (fpr, tpr) in curves.items():
            c, lw, ls = style.get(name, ("#666", 1, "-"))
            a = res.set_index("method").loc[name, "AUROC"]
            ax.plot(fpr, tpr, color=c, lw=lw, ls=ls, label=f"{name.replace('_', ' ')} ({a:.2f})")
        ax.set_xlabel("False-positive rate"); ax.set_ylabel("True-positive rate")
        ax.legend(fontsize=5.4, loc="upper left", bbox_to_anchor=(-0.35, -0.28), ncol=2, title="AUROC in brackets",
                  title_fontsize=5.6)
        ax.set_xlim(0, 1); ax.set_ylim(0, 1.01); ax.grid(True, color=C_GRID, lw=0.5)

        ax = fig.add_subplot(gs[1, 2]); ax.text(-0.62, 1.06, "e", transform=ax.transAxes, fontsize=10, fontweight="bold")
        ax.set_title("AUROC, 95% CI", loc="left", fontsize=7.5)
        r = res[res.method != "random"].sort_values("AUROC")
        y = np.arange(len(r))
        dy = 0.17 if lp2 is not None else 0.0
        ax.errorbar(r.AUROC, y + dy, xerr=[r.AUROC - r.AUROC_lo, r.AUROC_hi - r.AUROC], fmt="o", ms=4,
                    color=C_EFF, ecolor=C_INK, elinewidth=0.7, capsize=2, label="random negatives")
        lo_all = float(r.AUROC_lo.min())
        if lp2 is not None:   # same methods, harder test: negatives as popular as the positives
            r2 = lp2[0].set_index("method").reindex(r.method)
            ax.errorbar(r2.AUROC, y - dy, xerr=[r2.AUROC - r2.AUROC_lo, r2.AUROC_hi - r2.AUROC], fmt="o", ms=4,
                        markerfacecolor="white", markeredgecolor=C_CON, markeredgewidth=1.1, ecolor=C_CON,
                        elinewidth=0.7, capsize=2, label="degree-matched")
            lo_all = min(lo_all, float(r2.AUROC_lo.min()))
            ax.legend(fontsize=5.6, loc="upper left", bbox_to_anchor=(-0.05, -0.2), handletextpad=0.3)
        ax.axvline(0.5, ls="--", color=C_GREY, lw=0.8)
        ax.set_ylim(-0.9, len(r) - 0.5)
        ax.text(0.51, -0.75, "random", fontsize=5.5, color="#666", ha="left")
        short = {"logistic regression (all features)": "logistic regr.", "resource_allocation": "resource alloc.",
                 "shared_cancers": "shared cancers", "paths_len3": "3-step paths", "preferential_attachment": "pref. attach."}
        ax.set_yticks(y, [short.get(m, m) for m in r.method], fontsize=6)
        ax.set_xlim(min(0.3, lo_all - 0.05), 1.03); ax.set_xlabel("AUROC"); ax.grid(True, axis="x", color=C_GRID, lw=0.5)
    out.mkdir(parents=True, exist_ok=True)
    for ext in ("pdf", "svg", "png"):
        fig.savefig(out / f"Fig6_knowledge_graph.{ext}", dpi=300 if ext == "png" else None, bbox_inches="tight")
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--reports", nargs="+", required=True)
    ap.add_argument("--split-year", type=int, default=2021)
    ap.add_argument("--window", type=int, default=3, help="years of labels for the training task")
    ap.add_argument("--neg-ratio", type=int, default=20, help="negatives sampled per positive")
    ap.add_argument("--min-each", type=int, default=3)
    ap.add_argument("--minority", type=float, default=0.3)
    ap.add_argument("--top-n", type=int, default=70, help="edges drawn in the network panel")
    ap.add_argument("--neg-sampling", choices=["random", "degree", "both"], default="both",
                    help="negatives for link prediction: uniform (standard) or degree-matched (controls for popularity)")
    ap.add_argument("--out", default="benchmark_results/b7_kg")
    a = ap.parse_args()
    out = Path(a.out); out.mkdir(parents=True, exist_ok=True)

    d = pd.concat([tidy(load_rows(Path(p))) for p in a.reports], ignore_index=True).drop_duplicates()
    print(f"🧬 {len(d):,} evidence rows, {d.pmid.nunique():,} papers, years {d.year.min()}–{d.year.max()}")
    G = build_graph(d)
    kinds = pd.Series([n[0] for n in G]).map({"G": "gene", "D": "drug", "C": "cancer"}).value_counts()
    gd = gene_drug_edges(G)
    res_e = [e for e in gd if e[2]["res"] > 0]
    con_e = [e for e in gd if e[2]["eff"] >= a.min_each and e[2]["res"] >= a.min_each
             and min(e[2]["eff"], e[2]["res"]) / (e[2]["eff"] + e[2]["res"]) >= a.minority]
    comms = nx.community.louvain_communities(G, seed=RNG_SEED, weight="papers")
    big = sorted(comms, key=len, reverse=True)[:8]
    comm_tab = pd.DataFrame([{"community": i + 1, "size": len(c),
                              "genes": ", ".join(sorted(n[1] for n in c if n[0] == "G")[:8]),
                              "drugs": ", ".join(sorted(n[1] for n in c if n[0] == "D")[:8]),
                              "cancers": ", ".join(sorted(n[1] for n in c if n[0] == "C")[:4])} for i, c in enumerate(big)])
    hubs = pd.DataFrame([{"node": n[1], "type": {"G": "gene", "D": "drug", "C": "cancer"}[n[0]], "degree": G.degree(n)}
                         for n in G]).sort_values("degree", ascending=False).head(25)
    print(f"   graph: {G.number_of_nodes():,} nodes ({dict(kinds)}), {G.number_of_edges():,} edges; "
          f"{len(gd)} gene–drug edges, {len(res_e)} with direct resistance, {len(con_e)} contradictions; "
          f"{len(comms)} communities")

    print(f"🤖 temporal link prediction: graph < {a.split_year}, predict new gene–drug relations from {a.split_year}")
    first = "random" if a.neg_sampling == "both" else a.neg_sampling
    lp = link_prediction(d, a.split_year, a.window, a.neg_ratio, first)
    lp2 = link_prediction(d, a.split_year, a.window, a.neg_ratio, "degree") if a.neg_sampling == "both" else None
    if lp is None:
        print("   ⚠️  not enough new relations in the train or test window; try another --split-year")
    for tag, x in [(first, lp), ("degree", lp2)]:
        if x is not None:
            print(f"   negatives: {tag}")
            print(x[0][["method", "AUROC", "AUROC_lo", "AUROC_hi", "avg_precision"]].round(3).to_string(index=False))

    figure(G, d, lp, out, a.min_each, a.minority, a.top_n, lp2)
    nx.write_graphml(nx.relabel_nodes(G, {n: f"{n[0]}:{n[1]}" for n in G}), out / "megamine_evidence_graph.graphml")
    with pd.ExcelWriter(out / "b7_kg_results.xlsx") as xw:
        pd.DataFrame([{"nodes": G.number_of_nodes(), "edges": G.number_of_edges(), **{f"{k}_nodes": v for k, v in kinds.items()},
                       "gene_drug_edges": len(gd), "resistance_edges": len(res_e), "contradiction_edges": len(con_e),
                       "communities": len(comms), "papers": d.pmid.nunique()}]).to_excel(xw, sheet_name="summary", index=False)
        hubs.to_excel(xw, sheet_name="hubs", index=False)
        comm_tab.to_excel(xw, sheet_name="communities", index=False)
        pd.DataFrame([{"gene": u[1], "drug": v[1], "papers": e["papers"], "efficacy": e["eff"], "resistance": e["res"]}
                      for u, v, e in con_e]).to_excel(xw, sheet_name="contradictions", index=False)
        if lp is not None:
            lp[0].to_excel(xw, sheet_name="link_prediction", index=False)
            lp[2].head(100).to_excel(xw, sheet_name="top_predictions", index=False)
            pd.DataFrame([lp[3]]).astype(str).T.to_excel(xw, sheet_name="lp_setup")
        if lp2 is not None:
            lp2[0].to_excel(xw, sheet_name="link_prediction_degree", index=False)

    lines = [f"Evidence graph from {d.pmid.nunique():,} papers ({d.year.min()}–{d.year.max()}): "
             f"{G.number_of_nodes():,} nodes, {G.number_of_edges():,} edges; {len(gd)} gene–drug relations, "
             f"{len(res_e)} with direct resistance evidence, {len(con_e)} contradiction edges, {len(comms)} communities.", ""]
    if lp is not None:
        m = lp[3]
        lines += [f"## Temporal link prediction", "",
                  f"Train: graph {m['train_graph_years']}, labels {m['train_labels']} ({m['train_pos']} new relations). "
                  f"Test: graph {m['test_graph_years']}, labels {m['test_labels']} ({m['test_pos']} new relations, "
                  f"{m['test_neg']} {m['negatives']}-sampled negatives). Bootstrap 95% CIs.", "",
                  "| Method | AUROC | Average precision |", "|---|---|---|"]
        for r in lp[0].itertuples():
            lines.append(f"| {r.method} | {r.AUROC:.3f} ({r.AUROC_lo:.3f}–{r.AUROC_hi:.3f}) | {r.avg_precision:.3f} |")
        lines += ["", f"Model coefficients (standardized log features): {m['coef']}"]
    if lp2 is not None:
        lines += ["", "## Same task, degree-matched negatives (controls for popularity)", "",
                  "| Method | AUROC | Average precision |", "|---|---|---|"]
        for r in lp2[0].itertuples():
            lines.append(f"| {r.method} | {r.AUROC:.3f} ({r.AUROC_lo:.3f}–{r.AUROC_hi:.3f}) | {r.avg_precision:.3f} |")
    write_summary(str(out / "SUMMARY.md"), "B7 — Knowledge graph & temporal link prediction", lines)
    print(f"   🖼  {out / 'Fig6_knowledge_graph.png'}")


if __name__ == "__main__":
    main()
