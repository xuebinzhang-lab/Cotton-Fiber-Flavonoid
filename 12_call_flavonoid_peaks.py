#!/usr/bin/env python3
"""Call GWAS peaks for panel280 and panel383 flavonoid traits."""
from __future__ import annotations

import argparse
import math
from pathlib import Path

import pandas as pd


TRAITS = [
    "Catechin",
    "Apigenin",
    "Hesperidin",
    "Morin",
    "Naringenin",
    "Phloretin",
    "Quercetin",
    "Rutin",
]


def load_thresholds(path: Path) -> tuple[float, float]:
    tb = pd.read_csv(path, sep="\t")
    suggestive = float(tb.loc[tb["threshold"] == "suggestive", "p"].iloc[0])
    significant = float(tb.loc[tb["threshold"] == "significant", "p"].iloc[0])
    return suggestive, significant


def call_peaks(
    panel: str,
    trait: str,
    ps_path: Path,
    suggestive_p: float,
    significant_p: float,
    gap_bp: int,
) -> list[dict]:
    cols = ["snp", "effect", "p"]
    df = pd.read_csv(ps_path, sep=r"\s+", header=None, names=cols, usecols=[0, 1, 2])
    df = df[df["p"] <= suggestive_p].copy()
    if df.empty:
        return []
    chrom_pos = df["snp"].str.extract(r"^([^:]+):(\d+)$")
    df["chr"] = chrom_pos[0]
    df["pos"] = pd.to_numeric(chrom_pos[1], errors="coerce")
    df = df.dropna(subset=["chr", "pos", "p"])
    if panel == "panel383" and trait == "Rutin":
        df = df[df["chr"] != "A08"].copy()
        if df.empty:
            return []
    df["pos"] = df["pos"].astype(int)
    df = df.sort_values(["chr", "pos"])

    out = []
    for chrom, x in df.groupby("chr", sort=False):
        current = []
        last_pos = None
        peak_idx = 0
        for row in x.itertuples(index=False):
            if last_pos is None or row.pos - last_pos <= gap_bp:
                current.append(row)
            else:
                peak_idx += 1
                out.append(summarize_peak(panel, trait, chrom, peak_idx, current, significant_p))
                current = [row]
            last_pos = row.pos
        if current:
            peak_idx += 1
            out.append(summarize_peak(panel, trait, chrom, peak_idx, current, significant_p))
    return out


def summarize_peak(panel: str, trait: str, chrom: str, peak_idx: int, rows: list, significant_p: float) -> dict:
    best = min(rows, key=lambda r: r.p)
    positions = [r.pos for r in rows]
    min_p = float(best.p)
    return {
        "panel": panel,
        "trait": trait,
        "peak_id": f"{panel}_{trait}_{chrom}_{peak_idx}",
        "chr": chrom,
        "start": min(positions),
        "end": max(positions),
        "n_snp": len(rows),
        "top_snp": best.snp,
        "min_p": min_p,
        "top_minus_log10_p": -math.log10(min_p),
        "has_significant_snp": any(float(r.p) <= significant_p for r in rows),
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--root", default="/home/data/shawn/10.Gh_383_GWAS/FINAL_panel280")
    parser.add_argument("--gap-bp", type=int, default=1_000_000)
    args = parser.parse_args()

    root = Path(args.root)
    suggestive_p, significant_p = load_thresholds(root / "00_config" / "GEC_thresholds.tsv")
    rows = []
    for panel in ["panel280", "panel383"]:
        panel_dir = "280" if panel == "panel280" else "383"
        for trait in TRAITS:
            ps = root / "09_flavonoid_log2_gwas" / panel_dir / trait / f"{panel}_{trait}_log2.ps"
            rows.extend(call_peaks(panel, trait, ps, suggestive_p, significant_p, args.gap_bp))

    peak_table = pd.DataFrame(rows)
    summary_dir = root / "09_flavonoid_log2_gwas" / "summary"
    summary_dir.mkdir(parents=True, exist_ok=True)
    peak_table.to_csv(summary_dir / "panel280_383_flavonoid_log2_gwas_peaks.csv", index=False)

    if peak_table.empty:
        peak_summary = pd.DataFrame(columns=["panel", "trait", "suggestive_peaks", "significant_peaks", "top_peak_snp", "top_peak_minus_log10_p"])
    else:
        peak_summary = (
            peak_table.sort_values("min_p")
            .groupby(["panel", "trait"], as_index=False)
            .agg(
                suggestive_peaks=("peak_id", "count"),
                significant_peaks=("has_significant_snp", "sum"),
                top_peak_snp=("top_snp", "first"),
                top_peak_minus_log10_p=("top_minus_log10_p", "max"),
            )
        )
    peak_summary.to_csv(summary_dir / "panel280_383_flavonoid_log2_gwas_peak_summary.csv", index=False)


if __name__ == "__main__":
    main()
