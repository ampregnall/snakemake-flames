#!/usr/bin/env python
"""Standardise GWAS summary statistics and write the MAGMA input file.

Outputs
  --out-std    tab-separated, gzipped table with canonical columns
               (SNP CHR POS EA NEA BETA SE P EAF N; whichever are available)
  --out-magma  MAGMA --pval input: SNP P N (one row per rsID)
"""

from __future__ import annotations

import argparse
import logging

from flames_common import load_json_arg, setup_logging, standardise_sumstats

log = logging.getLogger("flames")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--sumstats", required=True)
    ap.add_argument("--columns", required=True, help="JSON mapping canonical -> file column")
    ap.add_argument("--sep", default="auto")
    ap.add_argument("--n", type=float, default=None, help="Constant sample size if no N column")
    ap.add_argument("--needs", default="magma,finemap", help="Comma list: magma,finemap")
    ap.add_argument("--out-std", required=True)
    ap.add_argument("--out-magma", required=True)
    ap.add_argument("--log", default=None)
    args = ap.parse_args()
    setup_logging(args.log)

    needs = tuple(x for x in args.needs.split(",") if x)
    df = standardise_sumstats(
        args.sumstats,
        load_json_arg(args.columns),
        sep=args.sep,
        n_constant=args.n,
        needs=needs,
    )
    df.to_csv(args.out_std, sep="\t", index=False, compression="gzip")
    log.info("Wrote standardised sumstats: %s", args.out_std)

    magma = df[["SNP", "P", "N"]].dropna()
    magma = magma.loc[magma["SNP"].astype(str).str.strip().ne("")]
    n_before = len(magma)
    # MAGMA requires unique SNP IDs; keep the most significant record per rsID.
    magma = magma.sort_values("P").drop_duplicates("SNP", keep="first")
    if len(magma) < n_before:
        log.warning("Dropped %d duplicate SNP IDs for MAGMA input", n_before - len(magma))
    magma["N"] = magma["N"].round().astype("int64")
    magma.to_csv(args.out_magma, sep="\t", index=False)
    log.info("Wrote MAGMA input (%d SNPs): %s", len(magma), args.out_magma)


if __name__ == "__main__":
    main()
