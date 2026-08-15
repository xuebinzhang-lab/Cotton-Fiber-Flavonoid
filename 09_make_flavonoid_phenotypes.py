#!/usr/bin/env python3
"""Prepare log2 EMMAX phenotype files for panel280 and panel383."""
from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd


def read_traits(path: Path) -> pd.DataFrame:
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


def make_phenotypes(tfam_path: Path, traits_path: Path, outdir: Path, transform: str = "log2") -> None:
    outdir.mkdir(parents=True, exist_ok=True)

    tfam = pd.read_csv(
        tfam_path,
        sep=r"\s+",
        header=None,
        names=["FID", "IID", "PAT", "MAT", "SEX", "PHENO"],
        dtype=str,
    )
    traits = read_traits(traits_path)
    rows = []

    for trait in traits.columns:
        values = traits.reindex(tfam["IID"])[trait].copy()
        if transform == "log2":
            values = values.mask(values <= 0, np.nan)
            values = np.log2(values)

        pheno = pd.DataFrame(
            {
                "FID": tfam["FID"].to_numpy(),
                "IID": tfam["IID"].to_numpy(),
                trait: values.to_numpy(),
            }
        )
        out = pheno.copy()
        out[trait] = out[trait].map(lambda x: "NA" if pd.isna(x) else f"{float(x):.10g}")

        suffix = ".log2.emmax.txt" if transform == "log2" else ".emmax.txt"
        phe_file = outdir / f"{trait}{suffix}"
        out.to_csv(phe_file, sep="\t", header=False, index=False)

        rows.append(
            {
                "trait": trait,
                "pheno_file": str(phe_file),
                "samples": len(out),
                "nonmissing": int(pheno[trait].notna().sum()),
                "missing": int(pheno[trait].isna().sum()),
                "transform": transform,
            }
        )

    summary = pd.DataFrame(rows)
    summary.to_csv(outdir / "pheno_summary.tsv", sep="\t", index=False)
    print(summary.to_string(index=False))


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", default="/home/data/shawn/10.Gh_383_GWAS")
    ap.add_argument("--transform", choices=["none", "log2"], default="log2")
    args = ap.parse_args()

    root = Path(args.root)
    work = root / "FINAL_panel280" / "09_flavonoid_log2_gwas" / "phenotypes"

    make_phenotypes(
        root / "FINAL_panel280" / "02_emmax_inputs" / "final_gwas_data.tfam",
        root / "fiber-flavonoid-all.txt",
        work / "panel280",
        args.transform,
    )
    make_phenotypes(
        root / "Gh_383.maf0.05.int0.8.tfam",
        root / "fiber-flavonoid-all.txt",
        work / "panel383",
        args.transform,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
