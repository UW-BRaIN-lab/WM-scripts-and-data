"""
reproduce_oligo_figure.py

Pulls ONLY the lines from WM_oligo_revision_jan2026.ipynb that are needed to
reproduce the 4-panel figure you attached:

    a) GM OLs : UMAP  +  directed transition network (No AD)  +  (AD)
    b) WM OLs : UMAP  +  directed transition network (No AD)  +  (AD)
    c) GSEA (Reactome) NES heatmap, edge = Lipid remodeling -> Stress/ISR-reactive
    d) GSEA (GO_BP)    NES heatmap, edge = Lipid remodeling -> Stress/ISR-reactive

Everything else in the notebook (doublet QC, clustering-resolution comparisons,
DPT diagnostics, the many earlier draft versions of the network plot, the
stacked-bar composition plots, etc.) has been dropped -- it isn't part of
this figure.

Provenance (cell numbers refer to WM_oligo_revision_jan2026.ipynb):
    - state naming / colors / anchor layout .......... cells 87-92 (final = 92)
    - directed transition-probability + network plot .. cell 92 (most refined
      version: straight edges, only the 2 problem edges nudged apart, no
      giant curvature)
    - UMAP scatter colored by biological state .......... cells 87-89
    - per-edge leading-gene DE -> .rnk export ............ cell 94
    - GSEA preranked (Reactome / GO_BP only) ............. cell 95
    - NES-across-conditions heatmap ...................... cell 96
      (cell 96, not 97 -- 97 renames the x-axis to "GM Aged" / "GM High ADNC"
      which does NOT match your figure's "GM No AD / GM AD / WM No AD / WM AD"
      axis labels; cell 96 keeps the labels you actually used.)

You will need to run this on the machine/cluster where the h5ad file and
gseapy + internet access (Enrichr) are available.
"""

import os
import re
import glob
import numpy as np
import pandas as pd
import scanpy as sc
import matplotlib.pyplot as plt
import matplotlib.patheffects as pe
from sklearn.neighbors import NearestNeighbors

# ============================================================
# 0) CONFIG  (paths -- edit to match your environment)
# ============================================================
H5AD = "/Users/javier_1/Documents/WM_multiome_files/ols_all_tissues_oligoOnly_with_supertypes.h5ad"

OUTDIR   = "/Users/javier_1/Documents/WM_multiome_files/figs_oligo_transitions_by_condition"
RNK_DIR  = "/Users/javier_1/Documents/WM_multiome_files/edge_leading_genes_by_transition"
GSEA_DIR = "/Users/javier_1/Documents/WM_multiome_files/GSEA_edge_transitions"
FIGDIR   = os.path.join(GSEA_DIR, "figs_NES_by_condition_FIXED")
for d in (OUTDIR, RNK_DIR, GSEA_DIR, FIGDIR):
    os.makedirs(d, exist_ok=True)

TISSUES = ["WM", "GM"]
GROUPS  = ["AD", "No AD"]

STATE_COL_CANDIDATES = ["Supertype_named", "Supertype_fixed"]
MIN_STATE_CELLS = 2000

DPT_COL    = "oligo_dpt"
DPT_SAMPLE = 90000
EMBED_PREF = ["X_integrated.cca", "X_pca"]

DELTA_T  = 0.03   # min pseudotime increase to count as a "forward" graph edge
EDGE_MIN = 0.04   # only plot/analyze directed edges >= this probability

RENAME = {
    "Oligo_1": "NFOL / differentiating (BCAS1/ENPP6+)",
    "Oligo_2": "Lipid remodeling (APOE/ABCA1/LPL+)",
    "Oligo_3": "Mature myelinating (high myelin)",
    "Oligo_4": "Stress/ISR-reactive OLs",
}
ROOT_STATE = "NFOL / differentiating (BCAS1/ENPP6+)"

# same colors everywhere (matches the figure: Lipid=blue, Mature=orange, NFOL=green, Stress=red)
STATE_COLOR = {
    "Lipid remodeling (APOE/ABCA1/LPL+)":    "#0072B2",  # blue
    "Mature myelinating (high myelin)":      "#D55E00",  # orange
    "NFOL / differentiating (BCAS1/ENPP6+)": "#009E73",  # green
    "Stress/ISR-reactive OLs":                "#D62728", # red
}
FALLBACK = ["#56B4E9", "#CC79A7", "#F0E442", "#000000"]

ANCHOR_POS = {
    "NFOL / differentiating (BCAS1/ENPP6+)": (-1.0,  0.0),
    "Lipid remodeling (APOE/ABCA1/LPL+)":    ( 0.0,  1.0),
    "Stress/ISR-reactive OLs":                ( 1.0, -1.0),
    "Mature myelinating (high myelin)":       ( 1.0,  0.0),
}
POS_RADIUS = 0.50

# nudge only the two edges that visually overlapped
EDGE_SHIFT_FORCE = {
    ("Stress/ISR-reactive OLs", "Lipid remodeling (APOE/ABCA1/LPL+)"): (+1.0, 0.085),
    ("Lipid remodeling (APOE/ABCA1/LPL+)", "NFOL / differentiating (BCAS1/ENPP6+)"): (+1.0, 0.085),
}

FIGSIZE_NET = (12.5, 7.5)
DPI_NET     = 220

UMAP_POINT_SIZE = 2.0
UMAP_ALPHA      = 0.65
UMAP_POINT_MAX  = 220_000

RANDOM_SEED = 7

# the single edge that panels c) and d) show
EDGE_SRC = "Lipid remodeling (APOE/ABCA1/LPL+)"
EDGE_DST = "Stress/ISR-reactive OLs"

# GSEA settings (cell 95)
PERMUTATIONS = 500
MIN_SIZE     = 15
MAX_SIZE     = 500
COLLECTIONS_WANTED = ["Reactome", "GO_BP"]   # panels c) and d) only

# DE settings (cell 94)
MAX_CELLS_PER_SIDE = 6000
MIN_EDGE_CELLS     = 400


# ============================================================
# 1) HELPERS  (cells 87-92)
# ============================================================
def pick_graph(ad):
    keys = list(getattr(ad, "obsp", {}).keys())
    if "connectivities" in keys:
        return "connectivities"
    if "distances" in keys:
        return "distances"
    if "neighbors" in ad.uns:
        for k in ("connectivities_key", "distances_key"):
            if k in ad.uns["neighbors"] and ad.uns["neighbors"][k] in keys:
                return ad.uns["neighbors"][k]
    raise KeyError(f"No usable graph in ad.obsp. Keys: {keys}")


def get_embedding(ad, pref=EMBED_PREF):
    for k in pref:
        if k in ad.obsm:
            return k
    raise KeyError(f"No embedding found among {pref}. Available: {list(ad.obsm.keys())}")


def _unit_perp(p1, p2):
    v = np.array(p2) - np.array(p1)
    n = np.linalg.norm(v)
    if n == 0:
        return np.array([0.0, 0.0])
    v = v / n
    return np.array([-v[1], v[0]])


def _shift_segment(p1, p2, sign, off):
    perp = _unit_perp(p1, p2)
    dp = sign * off * perp
    return (np.array(p1) + dp, np.array(p2) + dp, perp)


# ============================================================
# 2) LOAD + LABEL SETUP  (cell 87-92)
# ============================================================
ad = sc.read_h5ad(H5AD, backed="r")
obs = ad.obs.copy()

state_col = None
for c in STATE_COL_CANDIDATES:
    if c in obs.columns:
        state_col = c
        break
if state_col is None:
    raise KeyError(f"None of {STATE_COL_CANDIDATES} found in ad.obs")

if state_col == "Supertype_fixed":
    obs["Supertype_named"] = obs["Supertype_fixed"].astype(str).replace(RENAME)
else:
    obs["Supertype_named"] = obs[state_col].astype(str).replace(RENAME)
state_col = "Supertype_named"

graph_key = pick_graph(ad)
emb_key   = get_embedding(ad)
print("Using graph:", graph_key)
print("Using embedding:", emb_key)

full_pos = pd.Series(np.arange(obs.shape[0]), index=obs.index)

base_state_order = [
    "NFOL / differentiating (BCAS1/ENPP6+)",
    "Lipid remodeling (APOE/ABCA1/LPL+)",
    "Stress/ISR-reactive OLs",
    "Mature myelinating (high myelin)",
]


# ============================================================
# 3) PER-STRATUM PSEUDOTIME + DIRECTED TRANSITION MATRIX
#    (the compute block inside the TISSUE/GROUP loop in cell 92,
#     refactored into a function so it can be reused for the
#     edge-specific DE step in section 5 without recomputing)
# ============================================================
def compute_stratum(TISSUE, GROUP):
    mask = (obs["Tissue"].astype(str) == TISSUE) & (obs["Group"].astype(str) == GROUP)
    obs_sub = obs.loc[mask].copy()
    if obs_sub.shape[0] == 0:
        print(f"Skipping {TISSUE}/{GROUP}: no cells")
        return None

    keep_states = obs_sub[state_col].value_counts()
    keep_states = keep_states[keep_states >= MIN_STATE_CELLS].index.tolist()
    obs_sub = obs_sub[obs_sub[state_col].isin(keep_states)].copy()
    if obs_sub.shape[0] == 0:
        print(f"Skipping {TISSUE}/{GROUP}: no states >= {MIN_STATE_CELLS}")
        return None

    idx_full = obs_sub.index.values
    n_fit = min(DPT_SAMPLE, len(idx_full))
    rng = np.random.default_rng(RANDOM_SEED)
    fit_idx = rng.choice(idx_full, size=n_fit, replace=False)

    fit = ad[fit_idx, :].to_memory()
    fit.obs = obs.loc[fit_idx].copy()
    fit.obs[state_col] = obs_sub.loc[fit_idx, state_col].astype("category")

    sc.pp.neighbors(fit, use_rep=emb_key, n_neighbors=30)

    root_cells = fit.obs.index[fit.obs[state_col].astype(str) == ROOT_STATE]
    if len(root_cells) == 0:
        print(f"Skipping {TISSUE}/{GROUP}: root state missing")
        return None
    root_cell = sorted(root_cells)[0]
    fit.uns["iroot"] = int(np.where(fit.obs_names == root_cell)[0][0])
    sc.tl.dpt(fit, n_dcs=10)

    fit_dpt = fit.obs["dpt_pseudotime"].to_numpy(dtype=float)
    X_fit = np.array(fit.obsm[emb_key])
    X_all = np.array(ad[idx_full, :].obsm[emb_key])

    nn = NearestNeighbors(n_neighbors=15)
    nn.fit(X_fit)
    dist, neigh = nn.kneighbors(X_all, return_distance=True)

    w = 1.0 / (dist + 1e-8)
    w = w / w.sum(axis=1, keepdims=True)
    dpt_all = (w * fit_dpt[neigh]).sum(axis=1)
    dpt_all = (dpt_all - dpt_all.min()) / (dpt_all.max() - dpt_all.min() + 1e-12)
    obs_sub[DPT_COL] = dpt_all

    A = ad.obsp[graph_key].tocsr()
    glob_idx = full_pos.loc[idx_full].values.astype(int)
    A_sub = A[glob_idx, :][:, glob_idx].tocsr()

    present = set(obs_sub[state_col].astype(str).unique())
    state_order = [s for s in base_state_order if s in present] + \
                  [s for s in sorted(present) if s not in base_state_order]
    k = len(state_order)

    state_sizes = obs_sub[state_col].astype(str).value_counts().to_dict()
    state_to_i = {s: i for i, s in enumerate(state_order)}
    s_idx = obs_sub[state_col].astype(str).map(state_to_i).values.astype(int)
    t = obs_sub[DPT_COL].values.astype(float)

    P_counts = np.zeros((k, k), dtype=np.float64)
    for u in range(A_sub.shape[0]):
        start, end = A_sub.indptr[u], A_sub.indptr[u + 1]
        nbrs = A_sub.indices[start:end]
        if nbrs.size == 0:
            continue
        du = t[u]
        su = s_idx[u]
        tv = t[nbrs]
        forward = nbrs[(tv - du) >= DELTA_T]
        if forward.size == 0:
            continue
        for st in s_idx[forward]:
            P_counts[su, st] += 1.0

    row_sums = P_counts.sum(axis=1, keepdims=True)
    P_dir = np.divide(P_counts, np.maximum(row_sums, 1e-12))

    return dict(
        obs_sub=obs_sub, idx_full=idx_full, A_sub=A_sub,
        state_order=state_order, state_to_i=state_to_i, s_idx=s_idx,
        t=t, P_dir=P_dir, state_sizes=state_sizes,
    )


# ============================================================
# 4) NETWORK PLOT  (cell 92, final version)
# ============================================================
def draw_directed_network(P_dir, state_order, state_sizes, title, outpng, edge_min=EDGE_MIN):
    pos = {}
    unused = []
    for s in state_order:
        if s in ANCHOR_POS:
            pos[s] = np.array(ANCHOR_POS[s], dtype=float)
        else:
            unused.append(s)
    if len(unused) > 0:
        r = 0.70
        ang = np.linspace(0, 2 * np.pi, len(unused), endpoint=False)
        for s, a in zip(unused, ang):
            pos[s] = np.array([r * np.cos(a), r * np.sin(a)], dtype=float)
    for s in pos:
        pos[s] = POS_RADIUS * pos[s]

    sizes = np.array([state_sizes.get(s, 1) for s in state_order], dtype=float)
    node_sizes = 900 + 2200 * (sizes / sizes.max())

    fb = iter(FALLBACK * 20)
    node_colors = {s: (STATE_COLOR[s] if s in STATE_COLOR else next(fb)) for s in state_order}

    fig, ax = plt.subplots(figsize=FIGSIZE_NET, dpi=DPI_NET)
    ax.set_title(title, fontsize=16, pad=18)
    ax.axis("off")
    ax.set_aspect("equal", adjustable="box")

    for i, s in enumerate(state_order):
        x, y = pos[s]
        ax.scatter([x], [y], s=node_sizes[i], c=[node_colors[s]],
                   edgecolors="black", linewidths=1.2, zorder=3)
        ax.text(x, y, f"n={state_sizes.get(s, 0):,}", ha="center", va="center", fontsize=11, zorder=4)

    for i, src in enumerate(state_order):
        for j, dst in enumerate(state_order):
            if i == j:
                continue
            wgt = float(P_dir[i, j])
            if wgt < edge_min:
                continue

            p1, p2 = pos[src], pos[dst]
            edge_color = node_colors[src]
            lw = 1.2 + 8.0 * wgt

            bi = float(P_dir[j, i]) >= edge_min
            dash = (0, (2, 3)) if (not bi or i < j) else (3, (2, 3))

            src_shrink = 0.55 * (np.sqrt(node_sizes[i]) / 2.0) + 6
            dst_shrink = 0.55 * (np.sqrt(node_sizes[j]) / 2.0) + 10

            force = EDGE_SHIFT_FORCE.get((src, dst), None)
            if force is not None:
                sign, off = force
                p1s, p2s, perp = _shift_segment(p1, p2, sign=sign, off=off)
            else:
                p1s, p2s = np.array(p1), np.array(p2)
                perp = _unit_perp(p1, p2)

            ax.annotate(
                "", xy=p2s, xytext=p1s,
                arrowprops=dict(
                    arrowstyle="-|>", lw=lw, color=edge_color, linestyle=dash,
                    mutation_scale=18, connectionstyle="arc3,rad=0.0",
                    alpha=0.95, shrinkA=src_shrink, shrinkB=dst_shrink,
                ),
                zorder=6,
            )

            mid = 0.5 * (p1s + p2s)
            labelp = mid + (0.06 * perp)
            ann = ax.annotate(
                f"{wgt:.2f}", xy=mid, xytext=labelp,
                ha="center", va="center", fontsize=12, fontweight="bold",
                color=edge_color,
                arrowprops=dict(arrowstyle="-", lw=1.2, color=edge_color, alpha=0.9),
                zorder=7,
            )
            ann.set_path_effects([pe.withStroke(linewidth=3, foreground="white")])

    handles = [plt.Line2D([0], [0], marker="o", color="w",
                           markerfacecolor=node_colors[s], markeredgecolor="black",
                           markersize=14, label=s) for s in state_order]
    ax.legend(handles=handles, title="States (node colors)",
              loc="center left", bbox_to_anchor=(1.02, 0.50),
              frameon=True, fontsize=12, title_fontsize=13, borderaxespad=0.0)

    ax.text(0.99, 0.01,
            f"dotted arrows = graph-inferred; \u0394t \u2265 {DELTA_T:.2f}; showing edges \u2265 {edge_min:.2f}\n"
            f"edge color = source state",
            transform=ax.transAxes, ha="right", va="bottom", fontsize=10)

    xy = np.array(list(pos.values()))
    xmin, ymin = xy.min(axis=0)
    xmax, ymax = xy.max(axis=0)
    ax.set_xlim(xmin - 0.22, xmax + 0.22)
    ax.set_ylim(ymin - 0.22, ymax + 0.22)

    fig.tight_layout(pad=0.2)
    fig.savefig(outpng, dpi=DPI_NET, bbox_inches="tight", pad_inches=0.10)
    plt.close(fig)
    print("Saved:", outpng)
    return outpng


# ============================================================
# 5) UMAP PANEL  (cells 87-89, simplified to one tissue at a time
#    to match panels a)/b) in the figure)
# ============================================================
def plot_umap_single_tissue(obs, X2, state_col, tissue, ax=None):
    m = (obs["Tissue"].astype(str).values == tissue)
    X = X2[m, :]
    y = obs.loc[m, state_col].astype(str).values

    order = [s for s in STATE_COLOR.keys() if s in pd.unique(y)] + \
            [s for s in sorted(pd.unique(y)) if s not in STATE_COLOR]

    if ax is None:
        fig, ax = plt.subplots(figsize=(6, 5.5), dpi=160)

    for s in order:
        ms = (y == s)
        if ms.sum() == 0:
            continue
        ax.scatter(X[ms, 0], X[ms, 1], s=UMAP_POINT_SIZE,
                   c=STATE_COLOR.get(s, FALLBACK[0]), alpha=UMAP_ALPHA, linewidths=0)

    ax.set_title(f"{tissue} OLs", fontsize=16)
    ax.set_xticks([]); ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_visible(False)

    handles = [plt.Line2D([0], [0], marker="o", color="w",
                           markerfacecolor=STATE_COLOR.get(s, FALLBACK[0]),
                           markersize=8, label=s) for s in order]
    ax.legend(handles=handles, loc="upper right", frameon=True, fontsize=8)
    return ax


# ============================================================
# RUN sections 3+4: build the 4 network panels + the 2 UMAPs
# (panels a and b)
# ============================================================
strata = {}
for TISSUE in TISSUES:
    for GROUP in GROUPS:
        res = compute_stratum(TISSUE, GROUP)
        if res is not None:
            strata[(TISSUE, GROUP)] = res

for (TISSUE, GROUP), res in strata.items():
    GROUP_SAFE = GROUP.replace(" ", "_")
    outpng = os.path.join(
        OUTDIR,
        f"directed_transitions_pseudotime_STRINGENT_dt{DELTA_T:.2f}_emin{EDGE_MIN:.2f}_{TISSUE}_{GROUP_SAFE}.png"
    )
    title = (
        f"Directed transitions (root={ROOT_STATE}) | {TISSUE} | {GROUP}\n"
        f"(\u0394t \u2265 {DELTA_T:.2f}; edges \u2265 {EDGE_MIN:.2f})"
    )
    draw_directed_network(res["P_dir"], res["state_order"], res["state_sizes"], title, outpng)

# UMAP (from full ad.obsm["X_umap"] if present, else fall back to embedding)
if "X_umap" in ad.obsm:
    X2 = np.array(ad.obsm["X_umap"])
else:
    X2 = np.array(ad.obsm[emb_key][:, :2])

rng = np.random.default_rng(RANDOM_SEED)
N = obs.shape[0]
keep = rng.choice(np.arange(N), size=min(UMAP_POINT_MAX, N), replace=False) if N > UMAP_POINT_MAX else np.arange(N)
obs_plot = obs.iloc[keep].copy()
X2_plot = X2[keep, :]

fig, axes = plt.subplots(1, 2, figsize=(12, 5.5), dpi=160)
for ax, tissue in zip(axes, ["GM", "WM"]):
    plot_umap_single_tissue(obs_plot, X2_plot, state_col, tissue, ax=ax)
plt.tight_layout()
plt.savefig(os.path.join(OUTDIR, "umap_GM_WM_panels.png"), dpi=200)
plt.show()


# ============================================================
# 6) EDGE-SPECIFIC DE -> .rnk  (cell 94, restricted to ONE edge:
#    Lipid remodeling -> Stress/ISR-reactive, across all 4 strata)
# ============================================================
def sparse_max(X):
    try:
        import scipy.sparse as sp
        if sp.issparse(X):
            return float(X.data.max()) if X.nnz > 0 else 0.0
    except Exception:
        pass
    return float(np.max(X)) if X.size else 0.0


def transition_cells_for_edge(A_sub, s_idx, t, src_i, dst_i, delta_t):
    src_set, dst_set = set(), set()
    for u in range(A_sub.shape[0]):
        if s_idx[u] != src_i:
            continue
        start, end = A_sub.indptr[u], A_sub.indptr[u + 1]
        nbrs = A_sub.indices[start:end]
        if nbrs.size == 0:
            continue
        tv = t[nbrs]
        ok = nbrs[(tv - t[u]) >= delta_t]
        if ok.size == 0:
            continue
        ok = ok[s_idx[ok] == dst_i]
        if ok.size == 0:
            continue
        src_set.add(u)
        for v in ok:
            dst_set.add(int(v))
    return np.array(sorted(src_set), dtype=int), np.array(sorted(dst_set), dtype=int)


def run_edge_DE(ad_backed, obs_full, idx_full, src_cells_sub, dst_cells_sub, out_prefix):
    src_global = idx_full[src_cells_sub]
    dst_global = idx_full[dst_cells_sub]

    rng = np.random.default_rng(RANDOM_SEED)
    if len(src_global) > MAX_CELLS_PER_SIDE:
        src_global = rng.choice(src_global, size=MAX_CELLS_PER_SIDE, replace=False)
    if len(dst_global) > MAX_CELLS_PER_SIDE:
        dst_global = rng.choice(dst_global, size=MAX_CELLS_PER_SIDE, replace=False)

    idx_union = np.concatenate([src_global, dst_global])
    labels = np.array(["src"] * len(src_global) + ["dst"] * len(dst_global), dtype=object)

    ad_edge = ad_backed[idx_union, :].to_memory()
    ad_edge.obs = obs_full.loc[idx_union].copy()
    ad_edge.obs["edge_group"] = labels

    sc.pp.filter_genes(ad_edge, min_cells=10)

    xmax = sparse_max(ad_edge.X)
    if xmax > 30:
        sc.pp.normalize_total(ad_edge, target_sum=1e4)
        sc.pp.log1p(ad_edge)

    sc.tl.rank_genes_groups(
        ad_edge, groupby="edge_group", groups=["dst"], reference="src",
        method="wilcoxon", n_genes=ad_edge.n_vars, use_raw=False,
    )

    rg = ad_edge.uns["rank_genes_groups"]
    genes = pd.Series(rg["names"]["dst"]).astype(str).values
    logfc = np.array(rg["logfoldchanges"]["dst"], dtype=float)
    padj  = np.array(rg["pvals_adj"]["dst"], dtype=float)

    df = pd.DataFrame({"gene": genes, "logFC_dst_vs_src": logfc, "padj": padj})
    df = df.dropna(subset=["gene"]).drop_duplicates(subset=["gene"])
    df = df.replace([np.inf, -np.inf], np.nan).dropna(subset=["logFC_dst_vs_src"])
    df["score"] = df["logFC_dst_vs_src"] * (-np.log10(df["padj"].clip(lower=1e-300)))

    rnk_path = f"{out_prefix}.rnk"
    rnk = df[["gene", "score"]].replace([np.inf, -np.inf], np.nan).dropna()
    rnk = rnk.groupby("gene", as_index=False)["score"].mean().sort_values("score", ascending=False)
    rnk.to_csv(rnk_path, sep="\t", header=False, index=False)
    print("Saved:", rnk_path)
    return rnk_path


safe = lambda s: s.replace(" ", "_").replace("/", "_").replace("+", "pos").replace("(", "").replace(")", "").replace(",", "")

rnk_paths = []
for (TISSUE, GROUP), res in strata.items():
    state_to_i = res["state_to_i"]
    if EDGE_SRC not in state_to_i or EDGE_DST not in state_to_i:
        print(f"Skipping {TISSUE}/{GROUP}: edge states not both present")
        continue
    src_i, dst_i = state_to_i[EDGE_SRC], state_to_i[EDGE_DST]

    src_cells_sub, dst_cells_sub = transition_cells_for_edge(
        res["A_sub"], res["s_idx"], res["t"], src_i, dst_i, DELTA_T
    )
    if len(src_cells_sub) < MIN_EDGE_CELLS or len(dst_cells_sub) < MIN_EDGE_CELLS:
        print(f"Skipping {TISSUE}/{GROUP}: too few transition cells "
              f"(src={len(src_cells_sub)}, dst={len(dst_cells_sub)})")
        continue

    out_prefix = os.path.join(
        RNK_DIR, f"leading_edge_{TISSUE}_{GROUP.replace(' ', '_')}_{safe(EDGE_SRC)}__to__{safe(EDGE_DST)}"
    )
    rnk_paths.append(run_edge_DE(ad, obs, res["idx_full"], src_cells_sub, dst_cells_sub, out_prefix))


# ============================================================
# 7) GSEA PRERANK  (cell 95, restricted to Reactome + GO_BP)
# ============================================================
try:
    import gseapy as gp
except ImportError:
    raise ImportError("gseapy not installed. Run: pip install gseapy")


def _year_from_name(name):
    yrs = re.findall(r"(19|20)\d{2}", name)
    return int(yrs[-1]) if yrs else -1


def pick_latest_library(lib_list, keyword):
    hits = [x for x in lib_list if keyword.lower() in x.lower()]
    if not hits:
        return None
    return sorted(hits, key=lambda x: (_year_from_name(x), len(x)), reverse=True)[0]


libs = gp.get_library_name(organism="Human")
GENESETS = {
    "Reactome": pick_latest_library(libs, "Reactome"),
    "GO_BP":    pick_latest_library(libs, "GO_Biological_Process"),
}
GENESETS = {k: v for k, v in GENESETS.items() if v is not None and k in COLLECTIONS_WANTED}
print("Using gene set libraries:", GENESETS)


def parse_rnk(fp):
    base = os.path.basename(fp).replace(".rnk", "")
    m = re.match(r"leading_edge_([^_]+)_(.+?)_(.+)__to__(.+)$", base)
    if not m:
        return {"tissue": None, "group": None, "edge_key": base}
    tissue = m.group(1)
    group = m.group(2).replace("_", " ")
    src = m.group(3).replace("_", " ").replace("pos", "+")
    dst = m.group(4).replace("_", " ").replace("pos", "+")
    return {"tissue": tissue, "group": group, "src": src, "dst": dst, "edge_key": f"{src} \u2192 {dst}"}


all_rows = []
for rnk_fp in rnk_paths:
    info = parse_rnk(rnk_fp)
    tag = f"{info['tissue']}|{info['group']}|{info['edge_key']}".replace(" ", "_").replace("/", "_")

    rnk = pd.read_csv(rnk_fp, sep="\t", header=None, names=["gene", "score"]).dropna()
    rnk = rnk.groupby("gene", as_index=False)["score"].mean().sort_values("score", ascending=False)

    for gs_name, gs_lib in GENESETS.items():
        outdir = os.path.join(GSEA_DIR, tag, gs_name)
        os.makedirs(outdir, exist_ok=True)

        pre = gp.prerank(
            rnk=rnk, gene_sets=gs_lib, outdir=outdir,
            permutation_num=PERMUTATIONS, min_size=MIN_SIZE, max_size=MAX_SIZE,
            seed=RANDOM_SEED, processes=4, format="png", verbose=False,
        )
        res = pre.res2d.copy()
        res["tissue"] = info["tissue"]
        res["group"] = info["group"]
        res["edge"] = info["edge_key"]
        res["geneset_collection"] = gs_name
        res.to_csv(os.path.join(outdir, "gsea_results.csv"), index=False)

        keep_cols = [c for c in ["Term", "NES", "NOM p-val", "FDR q-val", "Lead_genes"] if c in res.columns]
        all_rows.append(res[keep_cols + ["tissue", "group", "edge", "geneset_collection"]].copy())

summary = pd.concat(all_rows, ignore_index=True)
summary_path = os.path.join(GSEA_DIR, "GSEA_edge_of_interest_summary.csv")
summary.to_csv(summary_path, index=False)
print("Wrote combined summary:", summary_path)


# ============================================================
# 8) HEATMAP  (cell 96 -- labels match the figure exactly:
#    "GM No AD", "GM AD", "WM No AD", "WM AD")
# ============================================================
COND_ORDER = ["GM | No AD", "GM | AD", "WM | No AD", "WM | AD"]
TOP_TERMS = 18
Q_SIG, Q_STRICT = 0.25, 0.05
VMAX_FIXED = 2.0
FIGSIZE = (10.5, 8.8)
DPI = 160
plt.rcParams["font.family"] = "DejaVu Sans"

df = pd.read_csv(summary_path)
qcol = "FDR q-val" if "FDR q-val" in df.columns else "fdr"

df["tissue"] = df["tissue"].astype(str).str.strip()
df["group"] = df["group"].astype(str).str.strip()
df["edge"] = df["edge"].astype(str).str.strip()

df.loc[df["group"].str.lower().eq("no"), "group"] = "No AD"
mask_bad = (df["group"] == "No AD") & (df["edge"].str.startswith("AD "))
df.loc[mask_bad, "edge"] = df.loc[mask_bad, "edge"].str.replace(r"^AD\s+", "", regex=True)

df["cond"] = df["tissue"] + " | " + df["group"]

cmap = plt.cm.coolwarm.copy()
cmap.set_bad(color="#E6E6E6")


def safe_name(s):
    return str(s).replace("/", "_").replace(" ", "_").replace("|", "_").replace("\u2192", "to")


def nice_cond_label(c):
    return c.replace(" | ", " ")


def plot_edge_heatmap(sub, edge_name, coll_name, outbase):
    nes = sub.pivot_table(index="Term", columns="cond", values="NES", aggfunc="mean").reindex(columns=COND_ORDER)
    qv = sub.pivot_table(index="Term", columns="cond", values=qcol, aggfunc="min").reindex(columns=COND_ORDER)

    qmin = qv.min(axis=1, skipna=True).fillna(1.0)
    nes_abs = nes.abs().max(axis=1, skipna=True).fillna(0.0)
    rank = pd.DataFrame({"qmin": qmin, "nes_abs": nes_abs}).sort_values(["qmin", "nes_abs"], ascending=[True, False])
    top_terms = rank.head(TOP_TERMS).index.tolist()

    nes = nes.loc[top_terms, COND_ORDER]
    qv = qv.loc[top_terms, COND_ORDER]

    mat = np.ma.masked_invalid(nes.values)
    fig, ax = plt.subplots(figsize=FIGSIZE, dpi=DPI)
    im = ax.imshow(mat, aspect="auto", interpolation="nearest", cmap=cmap, vmin=-VMAX_FIXED, vmax=VMAX_FIXED)

    ax.set_title(f"{edge_name}\n{coll_name} (NES across conditions)", fontsize=14, pad=12)
    ax.set_xticks(np.arange(len(COND_ORDER)))
    ax.set_xticklabels([nice_cond_label(c) for c in COND_ORDER], rotation=20, ha="right", fontsize=11)
    ax.set_yticks(np.arange(len(top_terms)))
    ax.set_yticklabels(top_terms, fontsize=10)

    for i in range(nes.shape[0]):
        for j in range(nes.shape[1]):
            val, q = nes.iat[i, j], qv.iat[i, j]
            if pd.isna(val):
                continue
            mark = "*" if pd.notna(q) and q <= Q_STRICT else ("\u2022" if pd.notna(q) and q <= Q_SIG else "")
            ax.text(j, i, f"{val:.2f}{mark}", ha="center", va="center", fontsize=10)

    cbar = fig.colorbar(im, ax=ax, fraction=0.04, pad=0.02)
    cbar.set_label("NES", fontsize=12)
    ax.text(0.995, -0.10, f"* q\u2264{Q_STRICT}   \u2022 q\u2264{Q_SIG}", transform=ax.transAxes,
            ha="right", va="top", fontsize=11)

    plt.subplots_adjust(left=0.52, right=0.90, top=0.90, bottom=0.18)
    png = outbase + ".png"
    fig.savefig(png, dpi=DPI)
    plt.show()
    plt.close(fig)
    print("Saved:", png)
    return png


edge_key = f"{EDGE_SRC} \u2192 {EDGE_DST}"
for coll in COLLECTIONS_WANTED:
    sub = df[(df["edge"] == edge_key) & (df["geneset_collection"] == coll)].copy()
    if sub.empty:
        print(f"No GSEA rows found for edge={edge_key}, collection={coll}")
        continue
    outbase = os.path.join(FIGDIR, f"NES_{safe_name(coll)}__{safe_name(edge_key)}")
    plot_edge_heatmap(sub, edge_name=edge_key, coll_name=coll, outbase=outbase)

print("\nDONE. Panels a/b networks + UMAP in:", OUTDIR)
print("Panels c/d heatmaps (Reactome, GO_BP) in:", FIGDIR)
