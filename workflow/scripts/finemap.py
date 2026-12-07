#!/usr/bin/env python
"""Identify lead loci and run single-causal-variant Bayesian fine-mapping.

Steps
  1. Distance-based clumping: genome-wide significant variants are ranked by P and
     greedily selected as lead variants; any variant within `--clump-distance` bp of
     an already-selected lead is absorbed into that locus.
  2. For each lead, all variants within +/- `--window` bp are fine-mapped with
     Wakefield approximate Bayes factors (single causal variant assumption):
         V = SE^2,  W = prior_sd^2,  r = W / (W + V),  z = BETA / SE
         log ABF = 0.5 * (log(1 - r) + r * z^2)
         PIP_i   = ABF_i / sum_j ABF_j          (within the locus)
  3. The credible set is the smallest set of variants whose PIPs sum to
     >= `--credible-interval`.
  4. FLAMES inputs (per-locus credible set files, index file, GenomicRiskLoci file)
     are written.
"""

from __future__ import annotations

import argparse
import logging
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.special import logsumexp

from flames_common import locus_name, read_table, setup_logging, write_flames_inputs

log = logging.getLogger("flames")


# ---------------------------------------------------------------------------
# Lead variant identification
# ---------------------------------------------------------------------------

def parse_regions(regions: list[str]) -> list[tuple[str, int, int]]:
    out = []
    for r in regions or []:
        chrom, span = r.replace("chr", "").split(":")
        start, end = span.replace(",", "").split("-")
        out.append((chrom, int(start), int(end)))
    return out


def in_regions(df: pd.DataFrame, regions: list[tuple[str, int, int]]) -> pd.Series:
    mask = pd.Series(False, index=df.index)
    for chrom, start, end in regions:
        mask |= (df["CHR"] == chrom) & df["POS"].between(start, end)
    return mask


def find_lead_variants(
    df: pd.DataFrame,
    p_threshold: float,
    clump_distance: int,
    min_maf: float = 0.0,
) -> pd.DataFrame:
    sig = df.loc[df["P"] <= p_threshold].copy()
    if min_maf > 0 and "EAF" in sig.columns:
        maf = np.minimum(sig["EAF"], 1 - sig["EAF"])
        sig = sig.loc[maf >= min_maf]
    if sig.empty:
        return sig

    # Rank by P, breaking ties (e.g. P underflow to 0) by |Z|.
    sig["_absz"] = (sig["BETA"] / sig["SE"]).abs()
    sig = sig.sort_values(["P", "_absz"], ascending=[True, False])

    leads = []
    for _, grp in sig.groupby("CHR", sort=False):
        picked: list[int] = []
        for idx, pos in zip(grp.index, grp["POS"].to_numpy()):
            if not picked or np.min(np.abs(np.asarray(picked) - pos)) > clump_distance:
                picked.append(pos)
                leads.append(idx)
    lead = sig.loc[leads].drop(columns="_absz")
    return lead.sort_values(["CHR", "POS"], key=_chr_sort_key).reset_index(drop=True)


def _chr_sort_key(s: pd.Series) -> pd.Series:
    if s.name == "CHR":
        order = {str(i): i for i in range(1, 23)} | {"X": 23, "23": 23, "Y": 24, "24": 24}
        return s.map(lambda c: order.get(str(c), 99))
    return s


# ---------------------------------------------------------------------------
# Fine-mapping
# ---------------------------------------------------------------------------

def wakefield_log_abf(beta: np.ndarray, se: np.ndarray, prior_sd: float) -> np.ndarray:
    z = beta / se
    v = se**2
    w = prior_sd**2
    r = w / (w + v)
    return 0.5 * (np.log1p(-r) + r * z**2)


def credible_set_mask(pip_sorted_desc: np.ndarray, interval: float) -> np.ndarray:
    """Keep variants until cumulative PIP first reaches `interval` (inclusive)."""
    cum = np.cumsum(pip_sorted_desc)
    prev = np.concatenate(([0.0], cum[:-1]))
    return prev < interval - 1e-9  # tolerance for floating-point cumsum


def finemap_locus(window_df: pd.DataFrame, prior_sd: float, interval: float) -> pd.DataFrame:
    d = window_df.copy()
    d["Z"] = d["BETA"] / d["SE"]
    d["LOG_ABF"] = wakefield_log_abf(d["BETA"].to_numpy(), d["SE"].to_numpy(), prior_sd)
    d["PIP"] = np.exp(d["LOG_ABF"] - logsumexp(d["LOG_ABF"].to_numpy()))
    d = d.sort_values("PIP", ascending=False).reset_index(drop=True)
    d["CUM_PIP"] = d["PIP"].cumsum()
    d["IN_CREDSET"] = credible_set_mask(d["PIP"].to_numpy(), interval)
    return d


# ---------------------------------------------------------------------------
# Nearest gene (optional, for the lead-variant report only)
# ---------------------------------------------------------------------------

def load_gene_loc(path: str) -> pd.DataFrame:
    """MAGMA-style gene location file: ID CHR START END [STRAND [SYMBOL]], no header."""
    g = pd.read_csv(path, sep=r"\s+", header=None, comment="#")
    names = ["GENE_ID", "CHR", "START", "END", "STRAND", "SYMBOL"][: g.shape[1]]
    g = g.iloc[:, : len(names)]
    g.columns = names
    if "SYMBOL" not in g.columns:
        g["SYMBOL"] = g["GENE_ID"]
    g["CHR"] = g["CHR"].astype(str).str.replace(r"^chr", "", regex=True, case=False)
    return g


def nearest_gene(lead: pd.DataFrame, genes: pd.DataFrame) -> pd.DataFrame:
    out_gene, out_dist = [], []
    by_chr = {c: grp for c, grp in genes.groupby("CHR")}
    for chrom, pos in zip(lead["CHR"], lead["POS"]):
        grp = by_chr.get(str(chrom))
        if grp is None or grp.empty:
            out_gene.append(pd.NA)
            out_dist.append(pd.NA)
            continue
        start, end = grp["START"].to_numpy(), grp["END"].to_numpy()
        dist = np.where((pos >= start) & (pos <= end), 0, np.minimum(np.abs(start - pos), np.abs(end - pos)))
        i = int(np.argmin(dist))
        out_gene.append(grp["SYMBOL"].iloc[i])
        out_dist.append(int(dist[i]))
    lead = lead.copy()
    lead["NEAREST_GENE"] = out_gene
    lead["DISTANCE"] = out_dist
    return lead


# ---------------------------------------------------------------------------

def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--sumstats", required=True, help="Standardised sumstats from prepare_sumstats.py")
    ap.add_argument("--p-threshold", type=float, default=5e-8)
    ap.add_argument("--clump-distance", type=int, default=1_000_000)
    ap.add_argument("--window", type=int, default=500_000, help="+/- bp around lead to fine-map")
    ap.add_argument("--prior-sd", type=float, default=0.15)
    ap.add_argument("--credible-interval", type=float, default=0.99)
    ap.add_argument("--min-maf", type=float, default=0.0)
    ap.add_argument("--exclude-regions", nargs="*", default=[], help="e.g. 6:28510120-33480577")
    ap.add_argument("--gene-loc", default=None, help="Optional gene location file for nearest-gene report")
    ap.add_argument("--out-dir", required=True, help="Directory for fine-mapping tables")
    ap.add_argument("--credset-dir", required=True)
    ap.add_argument("--annot-dir", required=True)
    ap.add_argument("--index-out", required=True)
    ap.add_argument("--loci-out", required=True)
    ap.add_argument("--log", default=None)
    args = ap.parse_args()
    setup_logging(args.log)

    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    df = read_table(args.sumstats, sep="\t")
    df["CHR"] = df["CHR"].astype(str)
    regions = parse_regions(args.exclude_regions)
    if regions:
        excl = in_regions(df, regions)
        log.info("Excluding %d variants in %d user-specified regions", int(excl.sum()), len(regions))
        df = df.loc[~excl]

    df["VARIANT_ID"] = df["CHR"] + ":" + df["POS"].astype(str) + ":" + df["EA"] + ":" + df["NEA"]
    # Remove exact duplicate variant records (keep most significant).
    df = df.sort_values("P").drop_duplicates("VARIANT_ID", keep="first")

    lead = find_lead_variants(df, args.p_threshold, args.clump_distance, args.min_maf)
    if lead.empty:
        raise SystemExit(
            f"No variants pass P <= {args.p_threshold:g}; nothing to fine-map. "
            "Lower `finemap.p_threshold` or supply credible sets instead (mode: credsets)."
        )
    lead["LOCUS"] = [locus_name(c, p) for c, p in zip(lead["CHR"], lead["POS"])]
    log.info("Identified %d lead variants", len(lead))

    by_chr = {c: grp for c, grp in df.groupby("CHR")}
    all_pips, loci_rows, summary = [], [], []
    for row in lead.itertuples(index=False):
        chr_df = by_chr[row.CHR]
        win = chr_df.loc[(chr_df["POS"] - row.POS).abs() <= args.window]
        fm = finemap_locus(win, args.prior_sd, args.credible_interval)
        fm.insert(0, "LOCUS", row.LOCUS)
        fm["LEAD_POS"] = row.POS
        all_pips.append(fm)
        cs = fm.loc[fm["IN_CREDSET"]]
        loci_rows.append(
            {"LOCUS": row.LOCUS, "CHR": row.CHR, "START": max(1, row.POS - args.window), "END": row.POS + args.window}
        )
        summary.append(
            {
                "LOCUS": row.LOCUS,
                "N_VARIANTS_WINDOW": len(fm),
                "CREDSET_SIZE": len(cs),
                "TOP_VARIANT": fm["VARIANT_ID"].iloc[0],
                "TOP_PIP": fm["PIP"].iloc[0],
            }
        )

    pips = pd.concat(all_pips, ignore_index=True)
    credsets = pips.loc[pips["IN_CREDSET"]].copy()

    # ---- reports ---------------------------------------------------------
    lead_report = lead.merge(pd.DataFrame(summary), on="LOCUS", how="left")
    if args.gene_loc:
        lead_report = nearest_gene(lead_report, load_gene_loc(args.gene_loc))
    lead_report.to_csv(out_dir / "lead_variants.tsv", sep="\t", index=False)

    cs_cols = ["LOCUS", "VARIANT_ID", "SNP", "CHR", "POS", "LEAD_POS", "EA", "NEA",
               "BETA", "SE", "P", "Z", "LOG_ABF", "PIP", "CUM_PIP"]
    cs_cols = [c for c in cs_cols if c in credsets.columns]
    credsets[cs_cols].to_csv(out_dir / "credible_sets.tsv", sep="\t", index=False)
    pips[[c for c in cs_cols + ["IN_CREDSET"] if c in pips.columns]].to_csv(
        out_dir / "all_window_pips.tsv.gz", sep="\t", index=False, compression="gzip"
    )
    log.info(
        "Credible sets: %d loci, median size %.0f variants",
        len(summary),
        float(np.median([s["CREDSET_SIZE"] for s in summary])),
    )

    # ---- FLAMES inputs ---------------------------------------------------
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
