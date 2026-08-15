#!/usr/bin/env python3
"""Compare Panel 280 flavonoid diversity to the full Panel 383 using PCA/Mahalanobis distance."""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats
from scipy.spatial.distance import cdist


def read_traits(path):
    traits = pd.read_csv(path, sep=None, engine="python", index_col=0)
    traits.index = traits.index.astype(str)
    return traits.apply(
        lambda col: pd.to_numeric(
            col.astype(str)
            .str.strip()
            .str.replace('"', "", regex=False)
            .str.replace(",", "", regex=False)
            .replace({"NA": np.nan, "": np.nan, "nan": np.nan}),
            errors="coerce",
        )
    )


def knn_impute(X, k=5):
    """Simple KNN imputation using Euclidean distance on standardized columns."""
    X = np.asarray(X, dtype=float)
    n_rows, n_cols = X.shape
    filled = X.copy()
    col_means = np.nanmean(X, axis=0)
    col_sds = np.nanstd(X, axis=0, ddof=1)
    col_sds[col_sds == 0] = 1.0
    z = (X - col_means) / col_sds
    z_filled = np.where(np.isnan(z), 0.0, z)

    for i in range(n_rows):
        for j in range(n_cols):
            if np.isnan(X[i, j]):
                row_vec = z_filled[i, :].reshape(1, -1)
                dists = cdist(row_vec, z_filled, metric="euclidean").ravel()
                dists[i] = np.inf
                valid = ~np.isnan(X[:, j])
                if valid.sum() == 0:
                    filled[i, j] = col_means[j]
                else:
                    # nearest valid neighbors for this column
                    neighbor_idx = np.argsort(np.where(valid, dists, np.inf))[:min(k, valid.sum())]
                    filled[i, j] = np.nanmean(X[neighbor_idx, j])
    return filled


def pca_scores(X, n_components=3):
    """PCA via SVD on standardized data."""
    Xc = X - X.mean(axis=0)
    U, s, Vt = np.linalg.svd(Xc, full_matrices=False)
    scores = U[:, :n_components] * s[:n_components]
    return scores


def main():
    base = Path("/home/data/shawn/10.Gh_383_GWAS")
    out = base / "FINAL_panel280" / "09_flavonoid_log2_gwas" / "diversity_simple"
    out.mkdir(parents=True, exist_ok=True)

    traits = read_traits(base / "fiber-flavonoid-all.txt")
    log_traits = np.log2(traits.mask(traits <= 0))
    imputed = knn_impute(log_traits.to_numpy(float), k=min(5, len(log_traits) - 1))

    # Standardize
    means = imputed.mean(axis=0)
    sds = imputed.std(axis=0, ddof=1)
    sds[sds == 0] = 1.0
    X = (imputed - means) / sds

    pcs = pca_scores(X, n_components=3)
    pca = pd.DataFrame(pcs, index=traits.index, columns=["PC1", "PC2", "PC3"])

    mu = pca.to_numpy(float).mean(axis=0)
    inv = np.linalg.pinv(np.cov(pca.to_numpy(float).T))
    centered = pca.to_numpy(float) - mu
    pca["mahal3"] = np.einsum("ij,jk,ik->i", centered, inv, centered)

    sel = pd.read_csv(
        base / "FINAL_panel280" / "01_panel" / "selected_ids.txt",
        sep=r"\s+",
        header=None,
        names=["FID", "IID"],
        dtype=str,
    )
    sel_ids = set(sel["IID"].astype(str))
    pca["group"] = np.where(pca.index.isin(sel_ids), "panel280", "non_panel")

    sel_vals = pca.loc[pca["group"].eq("panel280"), "mahal3"].to_numpy()
    exc_vals = pca.loc[pca["group"].eq("non_panel"), "mahal3"].to_numpy()
    all_vals = pca["mahal3"].to_numpy()

    summary = pd.Series(
        {
            "n_total_383": len(all_vals),
            "n_panel280": len(sel_vals),
            "n_non_panel": len(exc_vals),
            "selected_mean_mahal3": float(sel_vals.mean()),
            "excluded_mean_mahal3": float(exc_vals.mean()),
            "all383_mean_mahal3": float(all_vals.mean()),
            "selected_median_mahal3": float(np.median(sel_vals)),
            "excluded_median_mahal3": float(np.median(exc_vals)),
            "all383_median_mahal3": float(np.median(all_vals)),
            "mw_p_selected_vs_excluded": float(stats.mannwhitneyu(sel_vals, exc_vals, alternative="two-sided").pvalue),
            "delta_selected_minus_all383": float(sel_vals.mean() - all_vals.mean()),
        }
    )
    summary.to_csv(out / "panel280_flavonoid_diversity_vs383_summary.tsv", sep="\t", header=False)

    fig, ax = plt.subplots(figsize=(7.5, 4.8), dpi=200)
    parts = ax.violinplot([all_vals, sel_vals], positions=[1, 2], widths=0.8, showmeans=True, showextrema=False)
    for pc, color in zip(parts["bodies"], ["#bdbdbd", "#1f77b4"]):
        pc.set_facecolor(color)
        pc.set_edgecolor("black")
        pc.set_alpha(0.8)
    rng = np.random.default_rng(20260701)
    ax.scatter(rng.normal(1, 0.03, len(all_vals)), all_vals, s=8, color="#7f7f7f", alpha=0.18)
    ax.scatter(rng.normal(2, 0.03, len(sel_vals)), sel_vals, s=8, color="#1f77b4", alpha=0.35)
    ax.set_xticks([1, 2])
    ax.set_xticklabels(["all 383", "panel 280"])
    ax.set_ylabel("Mahalanobis distance in log2 flavonoid PCA space")
    ax.set_title("Panel 280 vs original 383")
    ax.text(
        0.98,
        0.98,
        f"selected mean = {summary['selected_mean_mahal3']:.3f}\n383 mean = {summary['all383_mean_mahal3']:.3f}\nMW p = {summary['mw_p_selected_vs_excluded']:.3g}",
        transform=ax.transAxes,
        ha="right",
        va="top",
        fontsize=9,
        bbox=dict(boxstyle="round,pad=0.25", facecolor="white", edgecolor="#bbbbbb"),
    )
    fig.tight_layout()
    fig.savefig(out / "panel280_flavonoid_diversity_vs383.png")
    plt.close(fig)
    print(summary.to_string())
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
