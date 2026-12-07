"""Shared helpers for the FLAMES pipeline scripts.

Kept dependency-light (numpy + pandas only) so it runs in the `finemap` pixi env.
"""

from __future__ import annotations

import gzip
import json
import logging
import sys
from pathlib import Path

import numpy as np
import pandas as pd

log = logging.getLogger("flames")

# Canonical column names used internally after standardisation.
STD_COLS = ["SNP", "CHR", "POS", "EA", "NEA", "BETA", "SE", "P", "EAF", "N"]

# Columns each downstream use needs.
REQUIRED = {
    "magma": ["SNP", "P", "N"],
    "finemap": ["CHR", "POS", "EA", "NEA", "BETA", "SE", "P"],
}


def setup_logging(log_file: str | None = None) -> None:
    handlers: list[logging.Handler] = [logging.StreamHandler(sys.stderr)]
    if log_file:
        Path(log_file).parent.mkdir(parents=True, exist_ok=True)
        handlers.append(logging.FileHandler(log_file, mode="w"))
    logging.basicConfig(
        level=logging.INFO,
        format="%(asctime)s [%(levelname)s] %(message)s",
        handlers=handlers,
        force=True,
    )


def load_json_arg(value: str) -> dict:
    """Snakemake passes nested config blocks to scripts as JSON strings."""
    return json.loads(value) if value else {}


def _sniff_sep(path: str | Path) -> str | None:
    opener = gzip.open if str(path).endswith((".gz", ".bgz")) else open
    with opener(path, "rt") as fh:
        header = fh.readline()
    if "\t" in header:
        return "\t"
    if "," in header:
        return ","
    return None  # whitespace


def read_table(path: str | Path, sep: str | None = "auto", usecols=None) -> pd.DataFrame:
    """Read a (optionally gzipped) delimited text file, or parquet."""
    path = str(path)
    if path.endswith(".parquet"):
        df = pd.read_parquet(path)
        if callable(usecols):
            df = df[[c for c in df.columns if usecols(c)]]
        elif usecols is not None:
            df = df[list(usecols)]
        return df
    if sep in (None, "auto"):
        sep = _sniff_sep(path)
    if sep is None or sep in ("whitespace", r"\s+"):
        return pd.read_csv(path, sep=r"\s+", usecols=usecols, engine="c")
    return pd.read_csv(path, sep=sep, usecols=usecols, low_memory=False)


def normalise_chr(series: pd.Series) -> pd.Series:
    """Strip any 'chr' prefix (and a trailing '.0' from float-parsed chromosomes)."""
    s = series.astype(str).str.strip()
    s = s.str.replace(r"^chr", "", regex=True, case=False)
    s = s.str.replace(r"\.0$", "", regex=True)
    return s


def standardise_sumstats(
    path: str,
    columns: dict,
    sep: str = "auto",
    n_constant: float | None = None,
    needs: tuple[str, ...] = ("magma", "finemap"),
) -> pd.DataFrame:
    """Read raw summary statistics and rename user columns to the canonical schema.

    `columns` maps canonical name (lower-case keys: snp, chr, pos, ea, nea, beta,
    se, p, eaf, n) -> column name in the user's file.
    """
    mapping = {k.upper(): v for k, v in (columns or {}).items() if v}
    unknown = set(mapping) - set(STD_COLS)
    if unknown:
        raise ValueError(f"Unknown sumstats column keys: {sorted(k.lower() for k in unknown)}")

    raw = read_table(path, sep=sep, usecols=lambda c: c in set(mapping.values()))
    missing_in_file = [v for v in mapping.values() if v not in raw.columns]
    if missing_in_file:
        raise ValueError(f"Columns not found in {path}: {missing_in_file}")

    df = raw.rename(columns={v: k for k, v in mapping.items()})
    df = df[[c for c in STD_COLS if c in df.columns]].copy()

    if "N" not in df.columns:
        if n_constant is None:
            if "magma" in needs:
                raise ValueError("No N column mapped and no constant `n` given; MAGMA requires N.")
        else:
            df["N"] = float(n_constant)

    required = sorted({c for need in needs for c in REQUIRED[need]})
    missing = [c for c in required if c not in df.columns]
    if missing:
        raise ValueError(
            f"Missing required columns for {list(needs)}: {[m.lower() for m in missing]}. "
            "Map them under `sumstats.columns` in the config."
        )

    n0 = len(df)
    for col in ("BETA", "SE", "P", "EAF", "N", "POS"):
        if col in df.columns:
            df[col] = pd.to_numeric(df[col], errors="coerce")
    if "CHR" in df.columns:
        df["CHR"] = normalise_chr(df["CHR"])
    for col in ("EA", "NEA"):
        if col in df.columns:
            df[col] = df[col].astype(str).str.upper()

    keep = df["P"].notna() & (df["P"] >= 0) & (df["P"] <= 1)
    if "finemap" in needs:
        keep &= df["BETA"].notna() & df["SE"].notna() & (df["SE"] > 0) & df["POS"].notna()
    df = df.loc[keep].copy()
    if "POS" in df.columns:
        df["POS"] = df["POS"].astype("int64")
    log.info("Loaded %d variants (%d dropped for missing/invalid values)", len(df), n0 - len(df))
    return df


# ---------------------------------------------------------------------------
# FLAMES input writers
# ---------------------------------------------------------------------------

def flames_chr(chrom) -> str | None:
    """Chromosome code FLAMES accepts (integer 1-23, X -> 23), else None."""
    c = str(chrom).upper().removeprefix("CHR")
    if c == "X":
        return "23"
    if c.isdigit() and 1 <= int(c) <= 23:
        return str(int(c))
    return None


def locus_name(chrom: str, pos: int) -> str:
    return f"chr{chrom}_{int(pos)}"


def write_flames_inputs(
    credsets: pd.DataFrame,
    loci: pd.DataFrame,
    credset_dir: str | Path,
    annot_dir: str | Path,
    index_out: str | Path,
    loci_out: str | Path,
) -> None:
    """Write per-locus credible set files plus the FLAMES index and GenomicRiskLoci files.

    credsets: columns LOCUS, VARIANT_ID (CHR:POS:A1:A2), PIP
    loci:     columns LOCUS, CHR, START, END  (one row per LOCUS)
    """
    credset_dir = Path(credset_dir).resolve()
    annot_dir = Path(annot_dir).resolve()
    credset_dir.mkdir(parents=True, exist_ok=True)
    annot_dir.mkdir(parents=True, exist_ok=True)

    # FLAMES casts chromosome to int: encode X as 23 and drop Y/MT/other contigs.
    loci = loci.copy()
    loci["CHR"] = loci["CHR"].map(flames_chr)
    dropped = loci.loc[loci["CHR"].isna(), "LOCUS"].tolist()
    if dropped:
        log.warning("Dropping %d loci on chromosomes FLAMES cannot handle: %s", len(dropped), dropped)
        loci = loci.loc[loci["CHR"].notna()]
    if loci.empty:
        raise SystemExit("No loci left to pass to FLAMES.")
    credsets = credsets.copy()
    parts = credsets["VARIANT_ID"].str.split(":", n=1, expand=True)
    credsets["VARIANT_ID"] = parts[0].map(flames_chr) + ":" + parts[1]

    loci = loci.reset_index(drop=True)
    loci["GenomicLocus"] = np.arange(1, len(loci) + 1)

    index_rows = []
    for row in loci.itertuples(index=False):
        cs = credsets.loc[credsets["LOCUS"] == row.LOCUS].sort_values("PIP", ascending=False)
        out = credset_dir / f"{row.LOCUS}.txt"
        pd.DataFrame({"cred1": cs["VARIANT_ID"].values, "prob1": cs["PIP"].values}).to_csv(
            out, sep="\t", index=False
        )
        index_rows.append(
            {
                "Filename": str(out),
                "GenomicLocus": row.GenomicLocus,
                "Annotfiles": str(annot_dir / f"FLAMES_annotated_{row.LOCUS}.txt"),
            }
        )

    Path(index_out).parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(index_rows).to_csv(index_out, sep="\t", index=False)
    loci[["GenomicLocus", "CHR", "START", "END"]].rename(
        columns={"CHR": "chr", "START": "start", "END": "end"}
    ).to_csv(loci_out, sep="\t", index=False)
    log.info("Wrote %d credible sets for FLAMES to %s", len(loci), credset_dir)
