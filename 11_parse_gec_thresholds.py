#!/usr/bin/env python3
from __future__ import annotations

import argparse
import math
import re
from pathlib import Path


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--gec-out-prefix", required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    prefix = Path(args.gec_out_prefix)
    sum_file = prefix.with_suffix(".sum")
    if sum_file.is_file():
        lines = [x.strip().split() for x in sum_file.read_text().splitlines() if x.strip()]
        if len(lines) >= 2 and "Effective_Number" in lines[0]:
            header = lines[0]
            vals = lines[1]
            rec = dict(zip(header, vals))
            effective_n = float(rec["Effective_Number"])
            suggestive_p = float(rec["Suggestive_P_Value"])
            significant_p = float(rec["Significant_P_Value"])
            rows = [
                ("effective_number", effective_n, "", "GEC Effective_Number"),
                ("suggestive", suggestive_p, -math.log10(suggestive_p), "GEC Suggestive_P_Value"),
                ("significant", significant_p, -math.log10(significant_p), "GEC Significant_P_Value"),
            ]
            out = Path(args.out)
            out.parent.mkdir(parents=True, exist_ok=True)
            with out.open("w") as handle:
                handle.write("threshold\tp\tminus_log10_p\tformula\n")
                for name, p, mlp, formula in rows:
                    handle.write(f"{name}\t{p}\t{mlp}\t{formula}\n")
            print(f"effective_n={effective_n}")
            print(f"suggestive={suggestive_p} {-math.log10(suggestive_p)}")
            print(f"significant={significant_p} {-math.log10(significant_p)}")
            return 0

    candidates = [prefix, prefix.with_suffix(".sum"), prefix.with_suffix(".log")]
    candidates.extend(prefix.parent.glob(prefix.name + "*"))
    text_parts = []
    for p in candidates:
        if p.is_file():
            try:
                text_parts.append(p.read_text(errors="ignore"))
            except OSError:
                pass
    text = "\n".join(text_parts)

    values = [float(x) for x in re.findall(r"estimated effective number of indpendent markers is\s+([0-9.eE+-]+)", text)]
    if not values:
        values = [float(x) for x in re.findall(r"effective number[^0-9]+([0-9]+(?:\.[0-9]+)?)", text, flags=re.I)]
    if not values:
        raise SystemExit(f"Could not parse effective marker number from {prefix} outputs")
    effective_n = sum(values)
    suggestive_p = 1.0 / effective_n
    significant_p = 0.05 / effective_n
    rows = [
        ("effective_number", effective_n, "", ""),
        ("suggestive", suggestive_p, -math.log10(suggestive_p), "1/effective_number"),
        ("significant", significant_p, -math.log10(significant_p), "0.05/effective_number"),
    ]
    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    with out.open("w") as handle:
        handle.write("threshold\tp\tminus_log10_p\tformula\n")
        for name, p, mlp, formula in rows:
            handle.write(f"{name}\t{p}\t{mlp}\t{formula}\n")
    print(f"effective_n={effective_n}")
    print(f"suggestive={suggestive_p} {-math.log10(suggestive_p)}")
    print(f"significant={significant_p} {-math.log10(significant_p)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
