"""Fast synthetic tests for the fine-mapping / credible-set scripts (finemap env)."""

import json
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

SCRIPTS = Path(__file__).resolve().parents[1] / "workflow" / "scripts"
sys.path.insert(0, str(SCRIPTS))

from finemap import credible_set_mask, find_lead_variants, wakefield_log_abf  # noqa: E402


def synth_sumstats(seed=1):
    rng = np.random.default_rng(seed)
    rows = []
    for chrom, causal in [("1", [1_000_000, 1_600_000, 5_000_000]), ("2", [3_000_000])]:
        pos = np.arange(100_000, 6_000_000, 2_000)
        z = rng.normal(size=pos.size)
        for c in causal:
            d = np.abs(pos - c)
            z += 9 * np.exp(-d / 3_000)  # strong signal decaying with distance
        se = np.full(pos.size, 0.02)
        rows.append(pd.DataFrame({
            "rsid": [f"rs{chrom}{p}" for p in pos], "chrom": f"chr{chrom}", "bp": pos,
            "a1": "A", "a2": "G", "b": z * se, "se": se,
            "pval": 2 * __import__("scipy.stats").stats.norm.sf(np.abs(z)), "n": 50000,
        }))
    return pd.concat(rows, ignore_index=True)


def test_abf_monotonic_in_z():
    labf = wakefield_log_abf(np.array([0.01, 0.05, 0.1]), np.array([0.02, 0.02, 0.02]), 0.15)
    assert np.all(np.diff(labf) > 0)


def test_credible_set_mask_includes_crossing_variant():
    pip = np.array([0.6, 0.3, 0.05, 0.05])
    assert credible_set_mask(pip, 0.9).tolist() == [True, True, False, False]
    assert credible_set_mask(pip, 0.95).tolist() == [True, True, True, False]


def test_clumping_merges_close_leads():
    df = pd.DataFrame({"CHR": ["1"] * 3 + ["2"], "POS": [100, 500_000, 2_000_000, 100],
                       "P": [1e-10, 1e-9, 1e-12, 1e-20], "BETA": 1.0, "SE": 0.1})
    lead = find_lead_variants(df, 5e-8, 1_000_000)
    assert sorted(zip(lead["CHR"], lead["POS"])) == [("1", 100), ("1", 2_000_000), ("2", 100)]


def run(script, *args):
    subprocess.run([sys.executable, str(SCRIPTS / script), *map(str, args)], check=True)


def test_end_to_end_sumstats_mode(tmp_path):
    raw = tmp_path / "raw.tsv.gz"
    synth_sumstats().to_csv(raw, sep="\t", index=False)
    cols = {"snp": "rsid", "chr": "chrom", "pos": "bp", "ea": "a1", "nea": "a2",
            "beta": "b", "se": "se", "p": "pval", "n": "n"}
    std, magma = tmp_path / "std.tsv.gz", tmp_path / "magma.tsv"
    run("prepare_sumstats.py", "--sumstats", raw, "--columns", json.dumps(cols),
        "--out-std", std, "--out-magma", magma)
    m = pd.read_csv(magma, sep="\t")
    assert list(m.columns) == ["SNP", "P", "N"]

    run("finemap.py", "--sumstats", std, "--out-dir", tmp_path / "fm",
        "--credset-dir", tmp_path / "cs", "--annot-dir", tmp_path / "annot",
        "--index-out", tmp_path / "index.tsv", "--loci-out", tmp_path / "loci.tsv")

    lead = pd.read_csv(tmp_path / "fm" / "lead_variants.tsv", sep="\t", dtype={"CHR": str})
    # 1.0 Mb and 1.6 Mb on chr1 are < 1 Mb apart -> one locus; plus 5 Mb and chr2.
    assert len(lead) == 3
    assert set(zip(lead["CHR"], lead["POS"])) == {("1", 1_000_000), ("1", 5_000_000), ("2", 3_000_000)}

    index = pd.read_csv(tmp_path / "index.tsv", sep="\t")
    loci = pd.read_csv(tmp_path / "loci.tsv", sep="\t")
    assert list(index.columns) == ["Filename", "GenomicLocus", "Annotfiles"]
    assert list(loci.columns) == ["GenomicLocus", "chr", "start", "end"]
    assert index["GenomicLocus"].tolist() == loci["GenomicLocus"].tolist()
    for f in index["Filename"]:
        cs = pd.read_csv(f, sep="\t")
        assert list(cs.columns) == ["cred1", "prob1"]
        assert cs["prob1"].sum() >= 0.99 - 1e-9
        assert cs["cred1"].str.match(r"^\d+:\d+:[ACGT]+:[ACGT]+$").all()


def test_import_credsets_long_table(tmp_path):
    cs = pd.DataFrame({
        "region": ["L1"] * 3 + ["L2"] * 2,
        "cs": [1, 1, 1, 1, 1],
        "variant_id": ["chr1:100:A:G", "1:200:C:T", "1_300_G_A", "2:5000:A:C", "2:5100:T:G"],
        "pip": [0.7, 0.2, 0.1, 0.9, 0.1],
    })
    path = tmp_path / "cs.tsv"
    cs.to_csv(path, sep="\t", index=False)
    run("import_credsets.py", "--credsets", path,
        "--columns", json.dumps({"locus": "region", "cs": "cs", "variant": "variant_id", "pip": "pip"}),
        "--subset-interval", 0.8,
        "--out-dir", tmp_path / "fm", "--credset-dir", tmp_path / "csd", "--annot-dir", tmp_path / "annot",
        "--index-out", tmp_path / "index.tsv", "--loci-out", tmp_path / "loci.tsv")
    index = pd.read_csv(tmp_path / "index.tsv", sep="\t")
    assert len(index) == 2
    first = pd.read_csv(index["Filename"][0], sep="\t")
    assert first["cred1"].tolist() == ["1:100:A:G", "1:200:C:T"]  # trimmed to 0.8 cumulative
    loci = pd.read_csv(tmp_path / "loci.tsv", sep="\t")
    assert loci["start"].min() >= 1


def test_flames_chromosome_encoding(tmp_path):
    cs = pd.DataFrame({
        "region": ["LX", "LX", "LY"],
        "variant_id": ["chrX:100:A:G", "X:200:C:T", "Y:300:G:A"],
        "pip": [0.9, 0.1, 1.0],
    })
    path = tmp_path / "cs.tsv"
    cs.to_csv(path, sep="\t", index=False)
    run("import_credsets.py", "--credsets", path,
        "--columns", json.dumps({"locus": "region", "variant": "variant_id", "pip": "pip"}),
        "--out-dir", tmp_path / "fm", "--credset-dir", tmp_path / "csd", "--annot-dir", tmp_path / "annot",
        "--index-out", tmp_path / "index.tsv", "--loci-out", tmp_path / "loci.tsv")
    loci = pd.read_csv(tmp_path / "loci.tsv", sep="\t")
    assert loci["chr"].tolist() == [23]  # X -> 23, Y dropped
    index = pd.read_csv(tmp_path / "index.tsv", sep="\t")
    assert pd.read_csv(index["Filename"][0], sep="\t")["cred1"].tolist() == ["23:100:A:G", "23:200:C:T"]
