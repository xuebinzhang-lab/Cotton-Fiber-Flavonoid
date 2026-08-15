#!/usr/bin/env python3
"""Run EMMAX GWAS for panel280 and copy/regenerate panel383 results."""
from __future__ import annotations

import argparse
import concurrent.futures as futures
import shutil
import subprocess
from pathlib import Path


EMMAX = "/home/data/shawn/01.src/01.app/emmax/emmax_bin/emmax"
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


def run_emmax(
    dataset_name: str,
    trait: str,
    pheno: Path,
    genotype: str,
    kinship: str,
    covariate: str,
    outdir: Path,
    force: bool,
) -> tuple[str, str, str]:
    trait_dir = outdir / trait
    trait_dir.mkdir(parents=True, exist_ok=True)
    prefix = trait_dir / f"{dataset_name}_{trait}_log2"
    ps = Path(f"{prefix}.ps")
    log = Path(f"{prefix}.emmax.log")

    if ps.exists() and not force:
        return dataset_name, trait, "exists"

    cmd = [
        EMMAX,
        "-t",
        genotype,
        "-o",
        str(prefix),
        "-p",
        str(pheno),
        "-k",
        kinship,
        "-c",
        covariate,
        "-d",
        "10",
    ]
    with log.open("w") as handle:
        subprocess.run(cmd, stdout=handle, stderr=subprocess.STDOUT, check=True)
    return dataset_name, trait, "done"


def copy_panel383(src_root: Path, dst_root: Path, force: bool) -> list[tuple[str, str, str]]:
    results = []
    for trait in TRAITS:
        src_dir = src_root / "383" / trait
        dst_dir = dst_root / "383" / trait
        dst_dir.mkdir(parents=True, exist_ok=True)

        prefix = f"panel383_{trait}_log2"
        copied_any = False
        for suffix in [".ps", ".reml", ".emmax.log", ".log"]:
            src = src_dir / f"{prefix}{suffix}"
            dst = dst_dir / f"{prefix}{suffix}"
            if src.exists() and (force or not dst.exists()):
                shutil.copy2(src, dst)
                copied_any = True
            elif dst.exists():
                copied_any = True
        status = "copied" if copied_any else "missing"
        results.append(("panel383", trait, status))
    return results


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--root", default="/home/data/shawn/10.Gh_383_GWAS")
    parser.add_argument("--jobs", type=int, default=4)
    parser.add_argument("--force", action="store_true")
    parser.add_argument("--regenerate-383", action="store_true", help="Run EMMAX for panel383 instead of copying existing results.")
    args = parser.parse_args()

    root = Path(args.root)
    work = root / "FINAL_panel280" / "09_flavonoid_log2_gwas"
    pheno_base = work / "phenotypes"

    panel280_cfg = {
        "genotype": str(root / "FINAL_panel280" / "02_emmax_inputs" / "final_gwas_data"),
        "kinship": str(root / "FINAL_panel280" / "02_emmax_inputs" / "subpanel_rel.rel"),
        "covariate": str(root / "FINAL_panel280" / "02_emmax_inputs" / "subpanel.Cov_P3_emmax.cov"),
        "pheno_dir": pheno_base / "panel280",
        "outdir": work / "280",
    }

    panel383_cfg = {
        "genotype": str(root / "Gh_383.maf0.05.int0.8"),
        "kinship": str(root / "Gh_383.maf0.05.int0.8.hBN.kinf"),
        "covariate": str(root / "Cov_P3_emmax.cov"),
        "pheno_dir": pheno_base / "panel383",
        "outdir": work / "383",
    }

    # Verify inputs
    for cfg_name, cfg in [("panel280", panel280_cfg), ("panel383", panel383_cfg)]:
        for key in ("genotype", "kinship", "covariate"):
            path = Path(cfg[key])
            if key == "genotype":
                if not Path(str(path) + ".tped").exists() or not Path(str(path) + ".tfam").exists():
                    raise FileNotFoundError(f"{cfg_name} missing EMMAX TPED/TFAM prefix: {path}")
            elif not path.exists():
                raise FileNotFoundError(f"{cfg_name} missing {key}: {path}")
        pheno_files = list(Path(cfg["pheno_dir"]).glob("*.log2.emmax.txt"))
        if not pheno_files:
            raise FileNotFoundError(f"No phenotype files in {cfg['pheno_dir']}")
        for p in sorted(pheno_files):
            if not p.exists():
                raise FileNotFoundError(f"Missing phenotype file: {p}")

    results = []

    # Panel 280: always run EMMAX
    tasks_280 = []
    for pheno in sorted(panel280_cfg["pheno_dir"].glob("*.log2.emmax.txt")):
        trait = pheno.name.split(".log2.emmax.txt")[0]
        if trait not in TRAITS:
            continue
        tasks_280.append((trait, pheno))

    with futures.ThreadPoolExecutor(max_workers=args.jobs) as pool:
        future_list = [
            pool.submit(
                run_emmax,
                "panel280",
                trait,
                pheno,
                panel280_cfg["genotype"],
                panel280_cfg["kinship"],
                panel280_cfg["covariate"],
                panel280_cfg["outdir"],
                args.force,
            )
            for trait, pheno in tasks_280
        ]
        for fut in futures.as_completed(future_list):
            results.append(fut.result())

    # Panel 383: copy or regenerate
    if args.regenerate_383:
        tasks_383 = []
        for pheno in sorted(panel383_cfg["pheno_dir"].glob("*.log2.emmax.txt")):
            trait = pheno.name.split(".log2.emmax.txt")[0]
            if trait not in TRAITS:
                continue
            tasks_383.append((trait, pheno))
        with futures.ThreadPoolExecutor(max_workers=args.jobs) as pool:
            future_list = [
                pool.submit(
                    run_emmax,
                    "panel383",
                    trait,
                    pheno,
                    panel383_cfg["genotype"],
                    panel383_cfg["kinship"],
                    panel383_cfg["covariate"],
                    panel383_cfg["outdir"],
                    args.force,
                )
                for trait, pheno in tasks_383
            ]
            for fut in futures.as_completed(future_list):
                results.append(fut.result())
    else:
        src_root = root / "FINAL_panel245" / "09_flavonoid_log2_gwas"
        results.extend(copy_panel383(src_root, work, args.force))

    for ds, trait, status in sorted(results):
        print(f"{ds}\t{trait}\t{status}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
