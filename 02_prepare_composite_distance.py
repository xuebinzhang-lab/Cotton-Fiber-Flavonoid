#!/usr/bin/env python3
"""Prepare the genotype-metabolite composite distance for Core Hunter 3."""

from pathlib import Path

import numpy as np
import pandas as pd
from scipy.spatial.distance import pdist, squareform
from sklearn.decomposition import PCA
from sklearn.impute import KNNImputer
from sklearn.preprocessing import StandardScaler


PROJECT = Path(__file__).resolve().parents[1]
INPUTS = PROJECT / "inputs"
DISTANCE = PROJECT / "distance"
TRAITS = [
    "Apigenin",
    "Catechin",
    "Hesperidin",
    "Morin",
    "Naringenin",
    "Phloretin",
    "Quercetin",
    "Rutin",
]


def minmax_scale(matrix: np.ndarray) -> np.ndarray:
    """Scale the off-diagonal pairwise distances to [0, 1]."""
    upper = matrix[np.triu_indices_from(matrix, k=1)]
    low = np.nanmin(upper)
    high = np.nanmax(upper)
    if not np.isfinite(low) or not np.isfinite(high) or high <= low:
        return np.zeros_like(matrix)
    return (matrix - low) / (high - low)


def main() -> None:
    DISTANCE.mkdir(parents=True, exist_ok=True)

    id_table = pd.read_csv(
        DISTANCE / "geno383_1ibs.mdist.id",
        sep=r"\s+",
        header=None,
        names=["FID", "IID"],
        dtype=str,
    )
    sample_ids = id_table["IID"].tolist()
    genotype_distance = np.loadtxt(DISTANCE / "geno383_1ibs.mdist")

    traits = pd.read_csv(INPUTS / "fiber-flavonoid-all.txt", sep=None, engine="python")
    traits = traits.rename(columns={traits.columns[0]: "IID"}).set_index("IID")
    traits.index = traits.index.astype(str)
    missing_traits = sorted(set(TRAITS) - set(traits.columns))
    if missing_traits:
        raise ValueError(f"Missing required flavonoid columns: {missing_traits}")

    flavonoids = traits.loc[sample_ids, TRAITS].apply(
        lambda column: pd.to_numeric(
            column.astype(str)
            .str.strip()
            .str.replace(",", "", regex=False)
            .replace({"NA": np.nan, "": np.nan, "nan": np.nan}),
            errors="coerce",
        )
    )
    flavonoids = flavonoids.mask(flavonoids <= 0)
    all_missing = flavonoids.isna().all(axis=1)
    if all_missing.any():
        keep = ~all_missing.to_numpy()
        sample_ids = [sample_id for sample_id, keep_sample in zip(sample_ids, keep) if keep_sample]
        id_table = id_table.loc[keep].reset_index(drop=True)
        genotype_distance = genotype_distance[np.ix_(keep, keep)]
        flavonoids = flavonoids.loc[~all_missing]

    log2_flavonoids = np.log2(flavonoids)
    imputed = KNNImputer(n_neighbors=min(5, len(log2_flavonoids) - 1)).fit_transform(
        log2_flavonoids
    )
    standardized = StandardScaler().fit_transform(imputed)
    flavonoid_pcs = PCA(n_components=3, random_state=0).fit_transform(standardized)
    metabolite_distance = squareform(pdist(flavonoid_pcs, metric="euclidean"))

    genotype_distance = minmax_scale(genotype_distance)
    metabolite_distance = minmax_scale(metabolite_distance)
    composite_distance = 0.5 * genotype_distance + 0.5 * metabolite_distance
    np.fill_diagonal(composite_distance, 0.0)

    id_table.to_csv(DISTANCE / "analysis_samples.tsv", sep="\t", index=False)
    pd.DataFrame(
        flavonoid_pcs,
        index=sample_ids,
        columns=["PC1", "PC2", "PC3"],
    ).to_csv(DISTANCE / "flavonoid_pcs.tsv", sep="\t", index_label="IID")
    pd.DataFrame(
        composite_distance,
        index=sample_ids,
        columns=sample_ids,
    ).to_csv(DISTANCE / "corehunter3_composite_distance.csv", index_label="ID")
    pd.DataFrame(
        {
            "IID": sample_ids,
            "missing_before_imputation": flavonoids.isna().sum(axis=1).to_numpy(),
        }
    ).to_csv(DISTANCE / "metabolite_imputation_summary.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main()
