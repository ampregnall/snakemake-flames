#!/usr/bin/env python
"""Convert user-supplied credible sets into FLAMES inputs.

Accepts either
  * one long table holding all loci (a `locus` column identifies each locus), or
  * several files, one per locus (the file name stem is the locus ID unless a
    `locus` column is mapped).

Variants are identified by either a `variant` column (CHR:POS:A1:A2, CHR:POS:A1_A2,
CHR_POS_A1_A2, optionally 'chr'-prefixed) or by separate chr/pos/ea/nea columns.
An optional `cs` column splits multiple credible sets within a locus (e.g. SuSiE
L>1); each (locus, cs) pair becomes its own FLAMES credible set.
"""

from __future__ import annotations

import argparse
import logging
import re
from pathlib import Path

import numpy as np
import pandas as pd

from flames_common import load_json_arg, normalise_chr, read_table, setup_logging, write_flames_inputs

log = logging.getLogger("flames")

VARIANT_RE = re.compile(r"^(?:chr)?([0-9XYMTxymt]+)[:_](\d+)[:_]([A-Za-z*]+)[:_/]([A-Za-z*]+)$")


def parse_variant_ids(ids: pd.Series) -> pd.DataFrame:
    parsed = ids.astype(str).str.strip().str.extract(VARIANT_RE)
    bad = parsed[0].isna()
    if bad.any():
        examples = ids[bad].head(5).tolist()
        raise ValueError(f"{int(bad.sum())} variant IDs could not be parsed as CHR:POS:A1:A2, e.g. {examples}")
    parsed.columns = ["CHR", "POS", "EA", "NEA"]
    parsed["POS"] = parsed["POS"].astype("int64")
    return parsed


def load_credsets(paths: list[str], columns: dict, sep: str) -> pd.DataFrame:
    cols = {k.lower(): v for k, v in (columns or {}).items() if v}
    if "pip" not in cols:
        raise ValueError("credsets.columns.pip is required")
    has_variant = "variant" in cols
    has_parts = all(k in cols for k in ("chr", "pos", "ea", "nea"))
    if not (has_variant or has_parts):
        raise ValueError("Map either credsets.columns.variant or all of chr/pos/ea/nea")
    if "locus" not in cols and len(paths) == 1:
        raise ValueError(
            "A single credible-set file needs a `locus` column mapped; "
            "alternatively supply one file per locus."
        )

    frames = []
    for p in paths:
        d = read_table(p, sep=sep)
        missing = [v for v in cols.values() if v not in d.columns]
        if missing:
            raise ValueError(f"Columns {missing} not found in {p}")
        out = pd.DataFrame(index=d.index)
        out["LOCUS_RAW"] = d[cols["locus"]].astype(str) if "locus" in cols else Path(p).name.split(".")[0]
        out["CS"] = d[cols["cs"]].astype(str) if "cs" in cols else ""
        out["PIP"] = pd.to_numeric(d[cols["pip"]], errors="coerce")
        if has_variant:
            out[["CHR", "POS", "EA", "NEA"]] = parse_variant_ids(d[cols["variant"]]).values
        else:
            out["CHR"] = d[cols["chr"]].values
            out["POS"] = pd.to_numeric(d[cols["pos"]], errors="coerce").values
            out["EA"] = d[cols["ea"]].values
            out["NEA"] = d[cols["nea"]].values
        frames.append(out)

    df = pd.concat(frames, ignore_index=True)
    n0 = len(df)
    df = df.dropna(subset=["PIP", "POS"])
    if len(df) < n0:
        log.warning("Dropped %d rows with missing PIP/position", n0 - len(df))
    df["CHR"] = normalise_chr(df["CHR"])
    df["POS"] = df["POS"].astype("int64")
    df["EA"] = df["EA"].astype(str).str.upper()
    df["NEA"] = df["NEA"].astype(str).str.upper()
    df["VARIANT_ID"] = df["CHR"] + ":" + df["POS"].astype(str) + ":" + df["EA"] + ":" + df["NEA"]
    return df


def safe_name(s: str) -> str:
    return re.sub(r"[^A-Za-z0-9._-]+", "_", s).strip("_")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--credsets", nargs="+", required=True, help="One long file or one file per locus")
    ap.add_argument("--columns", required=True, help="JSON column mapping")
    ap.add_argument("--sep", default="auto")
    ap.add_argument("--window", type=int, default=500_000, help="Pad loci to at least +/- window around top variant")
    ap.add_argument("--subset-interval", type=float, default=None,
                    help="If set, trim each credible set to this cumulative PIP (e.g. 0.95)")
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--credset-dir", required=True)
    ap.add_argument("--annot-dir", required=True)
    ap.add_argument("--index-out", required=True)
    ap.add_argument("--loci-out", required=True)
    ap.add_argument("--log", default=None)
    args = ap.parse_args()
    setup_logging(args.log)

    df = load_credsets(args.credsets, load_json_arg(args.columns), args.sep)

    keep_rows, loci_rows, summary = [], [], []
    for (locus_raw, cs), grp in df.groupby(["LOCUS_RAW", "CS"], sort=False):
        grp = grp.sort_values("PIP", ascending=False).drop_duplicates("VARIANT_ID")
        if grp["CHR"].nunique() > 1:
            raise ValueError(f"Locus {locus_raw} spans multiple chromosomes")
        if args.subset_interval:
            prev = np.concatenate(([0.0], grp["PIP"].cumsum().to_numpy()[:-1]))
            grp = grp.loc[prev < args.subset_interval - 1e-9]
        name = safe_name(f"{locus_raw}_cs{cs}" if cs else str(locus_raw))
        grp = grp.assign(LOCUS=name)
        top = grp.iloc[0]
        loci_rows.append(
            {
                "LOCUS": name,
                "CHR": top["CHR"],
                "START": int(max(1, min(grp["POS"].min(), top["POS"] - args.window))),
                "END": int(max(grp["POS"].max(), top["POS"] + args.window)),
            }
        )
        summary.append(
            {"LOCUS": name, "CHR": top["CHR"], "TOP_VARIANT": top["VARIANT_ID"], "TOP_PIP": top["PIP"],
             "CREDSET_SIZE": len(grp), "SUM_PIP": grp["PIP"].sum()}
        )
        keep_rows.append(grp)

    credsets = pd.concat(keep_rows, ignore_index=True)
    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(summary).to_csv(out_dir / "lead_variants.tsv", sep="\t", index=False)
    credsets[["LOCUS", "VARIANT_ID", "CHR", "POS", "EA", "NEA", "PIP"]].to_csv(
        out_dir / "credible_sets.tsv", sep="\t", index=False
    )
    log.info("Imported %d credible sets (%d variants)", len(summary), len(credsets))

    write_flames_inputs(
        credsets[["LOCUS", "VARIANT_ID", "PIP"]],
        pd.DataFrame(loci_rows),
        credset_dir=args.credset_dir,
        annot_dir=args.annot_dir,
        index_out=args.index_out,
        loci_out=args.loci_out,
    )


if __name__ == "__main__":
    main()
