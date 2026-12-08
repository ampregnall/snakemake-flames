# FLAMES pipeline

A lightweight [Snakemake](https://snakemake.readthedocs.io) pipeline that runs
[FLAMES](https://github.com/Marijn-Schipper/FLAMES) effector-gene prioritisation from GWAS
summary statistics. All software environments are managed with [pixi](https://pixi.sh).

```
sumstats ─► standardise ─► lead loci + ABF fine-mapping ─────────────────────┐
                │                                                            │
                └─► MAGMA gene ─► MAGMA tissue (GTEx) ─┐                     │
                          └─────► PoPS ────────────────┴─► FLAMES annotate ─► FLAMES score
```

Each trait runs in one of two modes:

| mode       | you provide                                                | pipeline does                                    |
|------------|------------------------------------------------------------|--------------------------------------------------|
| `sumstats` | summary statistics                                         | lead loci → fine-mapping → MAGMA → PoPS → FLAMES |
| `credsets` | credible sets (e.g. SuSiE/FINEMAP) + sumstats for MAGMA    | MAGMA → PoPS → FLAMES                            |

In `credsets` mode you can also point at existing MAGMA/PoPS outputs (`precomputed:`), in which
case summary statistics are not needed at all.

## Quick start

```bash
# 1. Install pixi (https://pixi.sh), then from this directory:
pixi run install-all      # build all environments (do this once, before cluster runs)
pixi run setup            # check out the pinned FLAMES/PoPS commits (tools.yaml) into resources/

# 2. Get the reference data (not downloaded automatically)
#    - FLAMES Annotation_data, PoPS features, GTEx file gtex_v8_ts_avg_log2TPM.txt:
#        https://zenodo.org/records/12635505
#    - MAGMA binary, 1000G reference panel (bfile) and gene annotation/locations:
#        https://cncr.nl/research/magma/   (MAGMA is not on conda; set magma.bin or magma.setup_cmd)

# 3. Configure
cp config/config.yaml config/my_study.yaml   # edit paths, traits and column names

# 4. Run
pixi run dry-run --configfile config/my_study.yaml                 # check what will run
pixi run flames  --configfile config/my_study.yaml --cores 4        # local
pixi run flames-lsf --configfile config/my_study.yaml               # LSF cluster (see profiles/lsf)
```

Any extra Snakemake arguments can be appended, e.g. `--until credible_sets` to stop after
fine-mapping, or a target file such as `results/hcm/finemap/lead_variants.tsv`.

## Configuration

Everything lives in one YAML file. See [`config/config.yaml`](config/config.yaml) for the
annotated template. Minimal trait entry:

```yaml
traits:
  hcm:
    mode: sumstats
    sumstats:
      path: /path/to/hcm_meta.txt
      columns: {snp: MarkerName, chr: Chromosome, pos: Position, ea: Allele1, nea: Allele2,
                beta: Effect, se: StdErr, p: P-value}
      n: 74259          # or columns.n: <per-variant N column>
```

* **Column mapping**: map the canonical names `snp chr pos ea nea beta se p eaf n` to your
  file's headers. `snp` must be rsIDs matching the MAGMA reference panel.
  Delimiter is auto-detected (tab, comma, whitespace; `.gz` and `.parquet` are supported).
* **Credible sets** (`mode: credsets`): one long table with a `locus` column, a list of
  files, or a glob of per-locus files. Variants as one `variant` column
  (`CHR:POS:A1:A2`, `CHR_POS_A1_A2`, `chr` prefix OK) or as `chr/pos/ea/nea`. An optional
  `cs` column handles multiple credible sets per locus (SuSiE L>1).
* **Per-trait overrides**: any top-level block (`finemap`, `magma`, `pops`, `flames`,
  `build`) can be repeated inside a trait to override it for that trait only.
* **Cluster resources**: the `resources:` block sets `mem_mb`/`runtime` per rule.

## Pinned FLAMES / PoPS versions

`tools.yaml` pins each tool to a repository URL and a full commit SHA. Commit it with your
config so every run is reproducible.

* `pixi run setup` clones or checks out exactly the pinned commits into `resources/`. It
  refuses to overwrite uncommitted edits there; `--force` discards them.
* Every run checks `resources/` against `tools.yaml` before anything is scheduled, and
  **stops** if a checkout is on a different commit or has uncommitted changes.
* Each PoPS/FLAMES log starts with the exact commit used (with `-dirty` if there were local
  edits), e.g. `results/<trait>/logs/flames_annotate.log`.

Typical bug-fix loop for FLAMES:

```bash
# 1. Point the pin at your fork (one-off)
pixi run pin FLAMES master --url https://github.com/<you>/FLAMES.git

# 2. Reproduce / test a fix locally in resources/FLAMES, running the pipeline with
#    allow_unpinned_tools so local edits only trigger a warning:
pixi run flames --configfile config/my_study.yaml --config allow_unpinned_tools=true --cores 4

# 3. Commit + push the fix from resources/FLAMES (or merge it upstream), then move the pin:
pixi run pin FLAMES <branch|tag|sha>     # resolves to a full SHA and rewrites tools.yaml
pixi run check-tools                     # confirm everything matches
```

Output files from a run are not invalidated automatically when a pin moves. To regenerate
FLAMES results with the new code, delete `results/<trait>/flames/annotate` and
`results/<trait>/flames/scores` (FLAMES also skips loci whose annotated file already
exists), or run with `--forcerun flames_annotate`.

## Fine-mapping method

Ported from the original `bayesian_finemapping.R`, now in Python
(`workflow/scripts/finemap.py`, `finemap` pixi env: numpy/pandas/scipy only):

1. **Lead loci**: variants with `P ≤ p_threshold` (default 5e-8) are ranked by P and picked
   greedily; anything within `clump_distance` (default 1 Mb) of a picked lead joins its locus.
2. **Fine-mapping**: all variants within ± `window` (default 500 kb) of each lead are
   fine-mapped with Wakefield approximate Bayes factors, assuming a single causal variant:
   `r = W/(W+SE²)`, `log ABF = ½[log(1−r) + r·z²]`, `W = prior_sd²` (default 0.15²), and
   PIPs are ABFs normalised within the locus.
3. **Credible set**: the smallest set with cumulative PIP ≥ `credible_interval` (default 0.99).

The ABF approach needs no LD reference. For multiple causal variants per locus, run
SuSiE/FINEMAP yourself and use `mode: credsets`.

## Outputs

```
results/<trait>/
  sumstats/<trait>.std.tsv.gz      standardised summary statistics
  finemap/lead_variants.tsv        lead variants (+ nearest gene if a gene_loc file is set)
  finemap/credible_sets.tsv        all credible-set variants with Z, log ABF, PIP
  finemap/all_window_pips.tsv.gz   PIPs for every variant in every window
  magma/<trait>.genes.out|.raw     MAGMA gene analysis
  magma/<trait>.gtex.gsa.out       MAGMA GTEx tissue analysis
  pops/<trait>.preds               PoPS scores
  flames/credsets/, index.tsv, genomic_loci.tsv   FLAMES inputs
  flames/annotate/                 FLAMES annotated loci
  flames/scores/                   FLAMES gene scores (FLAMES_scores.pred / .raw)
  logs/                            one log per step
```

## Notes

* **FLAMES chromosomes** are parsed as integers. chrX is written as `23`; loci on Y/MT are
  dropped with a warning.
* **`flames.credset_95: false`** (the default) passes `--credset_95 False`, so FLAMES uses
  the credible sets as given. Set it to `true` to let FLAMES apply its own 95% trimming.
* **Local VEP / CADD** (`flames.vep`, `flames.cadd`): without them FLAMES calls the
  Ensembl VEP and CADD web APIs for every credible-set variant, which is slow and fails on
  nodes without internet. Local CADD needs tabix-indexed files (`.tbi` alongside);
  `tabix` ships in the `flames` env. Local VEP needs a VEP install or container plus an
  offline cache for the same build; `vep.bin` may be multi-word, e.g. on LPC:

  ```yaml
  flames:
    setup_cmd: "module load apptainer"
    vep:
      bin: "apptainer exec --bind /static /appl/containers/vep113.sif vep"
      cache: /static/vepcache113
  ```

  FLAMES builds the rest of the command itself (`-i/-o`, `--assembly`, `--offline`) and
  parses VEP's *default* output (`Gene`, `Extra`/`IMPACT`) across *all* consequences, so
  `--tab`, `--fields`, `--pick` and similar flags are rejected. FLAMES writes VEP's temp
  files to `$TMPDIR` (default `/tmp`); if your scheduler points `TMPDIR` elsewhere
  (e.g. `/scratch`), bind that into the container too (`--bind /static,/scratch`).
  CADD takes a list of files, typically the SNV and indel files:

  ```yaml
  flames:
    cadd:
      files:
        - /path/to/CADD/GRCh38/whole_genome_SNVs.tsv.gz
        - /path/to/CADD/GRCh38/gnomad.genomes.r4.0.indel.tsv.gz
  ```

  FLAMES itself accepts one CADD file, so the pipeline hands it
  `workflow/scripts/cadd_tabix.sh` as its "tabix". The wrapper queries every file and maps
  FLAMES's chromosome `23` to CADD's `X`. Variants in none of the files score 0.
* **Re-running FLAMES annotate**: FLAMES skips loci whose annotated file already exists.
  Delete `results/<trait>/flames/annotate/` to force re-annotation.
* **Environments**: `default` (Snakemake + LSF plugin), `finemap`, `pops` (numpy<2,
  pandas<2.3 for the 2020-era PoPS code), and `flames` (Python 3.10, xgboost 1.7.5 and
  scikit-learn 1.2.2, as pinned by FLAMES, so its bundled model loads; `src/` of the
  FLAMES checkout is put on `PYTHONPATH`). Each rule calls
  `pixi run -e <env>`. Run `pixi run install-all` before cluster runs so parallel jobs
  don't race to build environments.
* **Tests**: `pixi run -e finemap test` runs synthetic end-to-end tests of the
  fine-mapping and credible-set import.

## Layout

```
pixi.toml / pixi.lock      environments + tasks
config/config.yaml         annotated config template
workflow/Snakefile         pipeline
workflow/scripts/          prepare_sumstats.py, finemap.py, import_credsets.py, flames_common.py
workflow/tools.py          pinned-tool management (sync / check / pin)
tools.yaml                 FLAMES + PoPS repository URLs and pinned commits
profiles/lsf/              Snakemake LSF profile
tests/                     pytest suite
```
