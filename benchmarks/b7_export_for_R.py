"""
Export the data behind the knowledge-graph figure (new Figure 4) so R can draw it.

It uses the SAME functions and settings as b7_knowledge_graph.py (same graph, same
network layout, same link-prediction runs), and only writes the numbers to Excel.
No new analysis is done here.

Run from the megaMine folder (takes about as long as the original B7 run):

    PYTHONHASHSEED=0 python benchmarks/b7_export_for_R.py \
        --reports benchmark_results/b6_big_run/b6_evidence_clean.csv.gz

Output: figures/Fig4_knowledge_graph_source_data.xlsx with sheets
    Fig4a_nodes      genes and drugs in the network panel, with x/y position
    Fig4a_edges      gene-drug lines in the network panel, with colour group
    Fig4b_degree     degree distribution (how many genes/drugs have each degree)
    Fig4c_resistance top 10 drugs by papers with direct resistance evidence
    Fig4d_roc        ROC curves (random negatives)
    Fig4e_auroc      AUROC with 95% CI, random and degree-matched negatives
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import networkx as nx

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import RNG_SEED, load_rows
from b7_knowledge_graph import build_graph, gene_drug_edges, link_prediction, tidy


def network_layout(G, top_n):
    """Same selection and layout as panel a in b7_knowledge_graph.py."""
    E = sorted(gene_drug_edges(G), key=lambda e: -e[2]["papers"])[:top_n]
    H = nx.Graph(); H.add_edges_from((u, v, a) for u, v, a in E)
    H = H.subgraph(set().union(*[c for c in nx.connected_components(H) if len(c) >= 3])).copy()
    comps = sorted(nx.connected_components(H), key=len, reverse=True)
    pos, xoff = {}, 0.0
    for comp in comps:
        sub = H.subgraph(comp)
        p_ = nx.kamada_kawai_layout(sub) if len(comp) > 2 else nx.spring_layout(sub, seed=RNG_SEED)
        arr = np.array(list(p_.values())); arr -= arr.min(0)
        span = max(arr.max(0).max(), 1e-9); w = 1.0 * np.sqrt(len(comp) / len(comps[0]))
        sx = 1.6 if comp is comps[0] else 1.0
        for (n, _), xy in zip(p_.items(), arr):
            pos[n] = (xoff + xy[0] / span * w * sx, xy[1] / span * w)
        xoff += w * sx + 0.25
    return H, pos


def edge_group(a, min_each, minority):
    tot = a["eff"] + a["res"]
    if a["eff"] >= min_each and a["res"] >= min_each and min(a["eff"], a["res"]) / max(1, tot) >= minority:
        return "contested"
    return "resistance" if a["res"] > a["eff"] else "efficacy"


def thin_curve(fpr, tpr, n=400):
    """Keep about n points per ROC curve (enough to draw it smoothly, small file)."""
    idx = np.unique(np.r_[np.linspace(0, len(fpr) - 1, n).astype(int), len(fpr) - 1])
    return fpr[idx], tpr[idx]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--reports", nargs="+", required=True)
    ap.add_argument("--split-year", type=int, default=2021)
    ap.add_argument("--window", type=int, default=3)
    ap.add_argument("--neg-ratio", type=int, default=20)
    ap.add_argument("--min-each", type=int, default=3)
    ap.add_argument("--minority", type=float, default=0.3)
    ap.add_argument("--top-n", type=int, default=70)
    ap.add_argument("--out", default="figures/Fig4_knowledge_graph_source_data.xlsx")
    a = ap.parse_args()

    d = pd.concat([tidy(load_rows(Path(p))) for p in a.reports], ignore_index=True).drop_duplicates()
    print(f"{len(d):,} evidence rows, {d.pmid.nunique():,} papers")
    G = build_graph(d)

    # a. network
    H, pos = network_layout(G, a.top_n)
    nodes = pd.DataFrame([{"name": n[1], "type": "gene" if n[0] == "G" else "drug",
                           "x": pos[n][0], "y": pos[n][1], "degree_in_panel": H.degree(n)} for n in H])
    nodes = nodes.sort_values("degree_in_panel", ascending=False).reset_index(drop=True)
    nodes["label_rank"] = np.arange(1, len(nodes) + 1)          # 1 = biggest hub
    edges = pd.DataFrame([{"gene": (u if u[0] == "G" else v)[1], "drug": (v if v[0] == "D" else u)[1],
                           "papers": e["papers"], "efficacy_papers": e["eff"], "resistance_papers": e["res"],
                           "group": edge_group(e, a.min_each, a.minority),
                           "x": pos[u][0], "y": pos[u][1], "xend": pos[v][0], "yend": pos[v][1]}
                          for u, v, e in H.edges(data=True)])

    # b. degree distribution (gene-drug degree, whole graph)
    deg = []
    for kind, lab in [("G", "gene"), ("D", "drug")]:
        vals = [sum(1 for m in G[n] if m[0] in "GD") for n in G if n[0] == kind]
        v, c = np.unique(vals, return_counts=True)
        deg.append(pd.DataFrame({"type": lab, "degree": v, "nodes": c}))
    deg = pd.concat(deg, ignore_index=True)

    # c. top resistance drugs
    rd = d[d.resistance].groupby("drug").pmid.nunique().sort_values(ascending=False).head(10)
    alln = d.groupby("drug").pmid.nunique()
    res = pd.DataFrame({"drug": rd.index, "resistance_papers": rd.values,
                        "all_papers": alln[rd.index].values})
    res["percent"] = (100 * res.resistance_papers / res.all_papers).round(1)

    # d, e. temporal link prediction (same two runs as B7)
    lp = link_prediction(d, a.split_year, a.window, a.neg_ratio, "random")
    lp2 = link_prediction(d, a.split_year, a.window, a.neg_ratio, "degree")
    roc = []
    for name, (fpr, tpr) in lp[1].items():
        f, t = thin_curve(np.asarray(fpr), np.asarray(tpr))
        roc.append(pd.DataFrame({"method": name, "fpr": f, "tpr": t}))
    roc = pd.concat(roc, ignore_index=True)
    au = pd.concat([lp[0].assign(negatives="random"), lp2[0].assign(negatives="degree-matched")])
    au = au[["method", "negatives", "AUROC", "AUROC_lo", "AUROC_hi", "avg_precision"]]

    out = Path(a.out); out.parent.mkdir(parents=True, exist_ok=True)
    with pd.ExcelWriter(out) as xw:
        nodes.to_excel(xw, sheet_name="Fig4a_nodes", index=False)
        edges.to_excel(xw, sheet_name="Fig4a_edges", index=False)
        deg.to_excel(xw, sheet_name="Fig4b_degree", index=False)
        res.to_excel(xw, sheet_name="Fig4c_resistance", index=False)
        roc.to_excel(xw, sheet_name="Fig4d_roc", index=False)
        au.to_excel(xw, sheet_name="Fig4e_auroc", index=False)
    print(f"written: {out}")
    print(au.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
