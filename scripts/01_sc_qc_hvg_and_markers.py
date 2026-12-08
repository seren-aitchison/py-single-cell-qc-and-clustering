from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

results_dir = Path("results")
results_dir.mkdir(parents=True, exist_ok=True)
rng = np.random.default_rng(42)

n_cells, n_genes = 360, 200
clusters_true = np.repeat(["Cluster_A", "Cluster_B", "Cluster_C"], n_cells // 3)
counts = rng.poisson(lam=18, size=(n_cells, n_genes)).astype(float)
for idx, cl in enumerate(clusters_true):
    if cl == "Cluster_A":
        counts[idx, :12] += rng.poisson(lam=35, size=12)
    elif cl == "Cluster_B":
        counts[idx, 12:24] += rng.poisson(lam=35, size=12)
    else:
        counts[idx, 24:36] += rng.poisson(lam=35, size=12)

lib_size = counts.sum(axis=1)
mito_frac = rng.uniform(0.02, 0.24, size=n_cells)
keep_mask = (lib_size >= np.percentile(lib_size, 10)) & (mito_frac <= 0.18)

qc_counts = counts[keep_mask]
qc_clusters = clusters_true[keep_mask]
qc_lib = lib_size[keep_mask]

norm_expr = np.log1p((qc_counts / qc_lib[:, None]) * 10000.0)
gene_means = norm_expr.mean(axis=0)
gene_vars = norm_expr.var(axis=0, ddof=1)
hvg_idx = np.argsort(gene_vars)[::-1][:40]

marker_rows = []
for g in hvg_idx:
    gene_name = f"GENE_{g + 1:03d}"
    for cl in np.unique(qc_clusters):
        in_cl = norm_expr[qc_clusters == cl, g]
        out_cl = norm_expr[qc_clusters != cl, g]
        marker_rows.append({
            "gene": gene_name,
            "cluster": cl,
            "log_fc_approx": round(float(in_cl.mean() - out_cl.mean()), 3),
            "gene_var": round(float(gene_vars[g]), 4),
        })


pd.DataFrame(marker_rows).sort_values(["cluster", "log_fc_approx"], ascending=[True, False]).to_csv(
results_dir / "sc_cluster_markers.csv", index=False
)
pd.DataFrame([{
"raw_cells": n_cells,
"qc_retained_cells": int(keep_mask.sum()),
"qc_pass_pct": round(float(keep_mask.mean() * 100), 2),
"top_hvgs": len(hvg_idx),
"mean_hvg_variance": round(float(gene_vars[hvg_idx].mean()), 4),
}]).to_csv(results_dir / "sc_qc_summary.csv", index=False)

fig, ax = plt.subplots(figsize=(7.5, 4.5), dpi=300)
ax.scatter(gene_means, gene_vars, s=16, alpha=0.6, color="#2b5c8f", label="All Genes")
ax.scatter(gene_means[hvg_idx], gene_vars[hvg_idx], s=22, alpha=0.9, color="#d95f02", label="Top 40 HVGs")
ax.set_title("Single-Cell Mean-Variance Profile & HVG Selection")
ax.set_xlabel("Mean Log1p(CP10k) Expression")
ax.set_ylabel("Expression Variance")
ax.legend()
fig.tight_layout()
fig.savefig(results_dir / "sc_hvg_mean_variance.png")
plt.close(fig)
