# oxo-flow-rnaseq-star-deseq2 — RNA-seq: STAR alignment, DESeq2 differential expression and QC

<!-- oxo-flow-badges:start -->
[![oxo-flow](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/oxo-flow-community/oxo-flow-community.github.io/status/badges/oxo-flow-rnaseq-star-deseq2-rating.json&cacheSeconds=300)](https://oxo-flow-community.github.io/status/)
[![live](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/oxo-flow-community/oxo-flow-community.github.io/status/badges/oxo-flow-rnaseq-star-deseq2-live.json&cacheSeconds=300)](https://oxo-flow-community.github.io/status/)
[![upstream](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/oxo-flow-community/oxo-flow-community.github.io/status/badges/oxo-flow-rnaseq-star-deseq2-upstream.json&cacheSeconds=300)](https://oxo-flow-community.github.io/status/)
<!-- oxo-flow-badges:end -->

[![CI](https://github.com/oxo-flow-community/oxo-flow-rnaseq-star-deseq2/actions/workflows/ci.yml/badge.svg)](https://github.com/oxo-flow-community/oxo-flow-rnaseq-star-deseq2/actions/workflows/ci.yml)
[![License](https://img.shields.io/badge/license-Apache%202.0-blue.svg)](LICENSE)

> Official port of [`snakemake-workflows/rna-seq-star-deseq2`](https://github.com/snakemake-workflows/rna-seq-star-deseq2) @ `v3.1.2` — equivalent analysis steps invoked through oxo-flow; tool-version deviations from upstream are documented in [Fidelity](#fidelity) (e.g. biomaRt 2.62.0 vs upstream 2.68). Part of the [oxo-flow-community catalog](https://oxo-flow-community.github.io/).

This workflow takes paired-end RNA-seq reads through the complete
differential-expression analysis: it downloads the Ensembl reference genome
and annotation (default GRCh38, release 114, derived from
`ref_species`/`ref_release`/`ref_build`), builds a STAR index, trims reads
with fastp, aligns with STAR to produce sorted BAMs and per-gene counts,
runs RSeQC QC plus a MultiQC report, builds the gene count matrix (collapsing
technical replicates), annotates gene symbols via Ensembl biomaRt (or a
local offline gene-symbol map), and runs
DESeq2 to produce normalized counts, PCA plots and per-contrast
differential-expression results with ashr shrinkage and MA plots. Every
tool is pinned to an exact version in conda environments, so results are
reproducible run after run.

## Installation

### 1. Install oxo-flow

Requires **oxo-flow >= 0.17.0**; the scatter-script substitution used by
the `pca` rule, the per-unit metadata features (per-unit
`fastp_adapters`/`fastp_extra` lookup and the SRA auto-feed), and the
`report = "…"` caption annotations all need **>= 0.17.0** — on older
engines the scatter script would not receive `{variable}` and per-unit
metadata is unavailable. (Validated and CI-pinned on oxo-flow v0.38.0.)
Release binary (recommended):

```bash
curl -fL -o oxo-flow.tar.gz \
  https://github.com/Traitome/oxo-flow/releases/download/v0.38.0/oxo-flow-v0.38.0-x86_64-unknown-linux-gnu.tar.gz
echo "a8896481d03e1145925c1c3b58676ca8a3015d6ee657ff661d0b9ce9180cd84e  oxo-flow.tar.gz" | sha256sum -c -
tar xzf oxo-flow.tar.gz
sudo mv oxo-flow /usr/local/bin/
```

Alternatively via conda: `conda install -c bioconda oxo-flow-cli` (note the
bioconda package may lag the release binary; other platform binaries are
available on the [releases page](https://github.com/Traitome/oxo-flow/releases)).

### 2. Get this workflow

```bash
git clone https://github.com/oxo-flow-community/oxo-flow-rnaseq-star-deseq2.git
cd oxo-flow-rnaseq-star-deseq2
```

### 3. Requirements

- **Input data** — paired-end FASTQ reads, one `_R1.fastq.gz` / `_R2.fastq.gz`
  pair per unit key at `<raw_dir>/<unit-key>_R1.fastq.gz` (e.g.
  `raw/A-lane1_R1.fastq.gz`), declared in `config/units.tsv`; sample
  conditions in `config/samples.tsv`. Per-unit `fastp_adapters` /
  `fastp_extra` overrides and per-unit SRA accessions go in the matching
  columns of the metadata sheet (`[workflow] metadata_file`, default
  `config/units.tsv`; empty cells fall back to the global `[config]`
  values), not in a CLI-overridden `units_file`. The repo ships tiny demo
  fixtures at
  `test/fixtures/raw/` so the dry-run resolves every input; point `raw_dir`
  at your own data (e.g. `raw_dir = "raw"` in `main.oxoflow`).
- **Reference data** — the Ensembl genome FASTA (primary assembly with
  toplevel fallback) and annotation GTF (default GRCh38, release 114) are
  fetched automatically at run time over HTTPS from
  `https://ftp.ensembl.org/pub/release-<release>/...`, with URLs derived from
  `ref_species`/`ref_release`/`ref_build` (e.g. `mus_musculus`/`114`/`GRCm39`
  for mouse); invalid values fail fast. The path rules match the upstream
  ensembl wrappers v7.2.0: the `/pub/grch37/` branch is used only when
  `ref_release >= 81`, genome filenames append `.<release>` only for
  `ref_release <= 75`, and GRCh37 annotation requests above release 87 map
  the GTF filename to release 87 while keeping the requested release
  directory (legacy upstream combinations keep their upstream-derived paths,
  even where the Ensembl archive returns 404; see the Fidelity notes below
  for the exact path rules). Set `biomart_species` to match when changing species
  (`homo_sapiens` -> `hsapiens`, `mus_musculus` -> `mmusculus`).
  `gene_2_symbol` queries Ensembl biomaRt by default — **network access is
  required** for both the reference download and symbol annotation. For
  offline runs, point `genome_fasta` / `annotation_gtf` at local files and
  set `gene_symbol_map` to a local symbol map (see Configuration); the
  committed synthetic fixture map is
  `test/fixtures/reference/gene_symbol_map.tsv`, and `--profile tiny` runs
  the offline fixture workflow end to end.
- **Tools** — conda environments, all exact-pinned (`envs/*.yaml`): STAR
  2.7.11b, fastp 1.0.1, RSeQC 5.0.4, gffutils 0.13, pandas 2.3.2, MultiQC
  1.29, DESeq2 1.46.0 (r-stringr 1.5.1, r-ashr 2.2_63), biomaRt 2.62.0
  (r-tidyverse 2.0.0, r-dbplyr 2.5.0, r-cli 3.6.5), sra-tools 3.2.1, bwa
  0.7.19, samtools 1.22, curl 8.14.1 (reference downloads). **Conda or mamba
  is required.** `oxo-flow run` creates each content-addressed conda
  environment (`<name>-<hash8>`, hash of the YAML content) on first use and
  reuses it; no manual activation is needed. Inspect/check them with
  `oxo-flow env list main.oxoflow` and `oxo-flow env check main.oxoflow`
  (`env check` verifies backend/spec readiness; it does not build envs).
  For pre-staged/offline hosts, create the exact runtime envs ahead of time
  with `conda env create -n <yaml-name>-<sha256(envs/<spec>)[:8]> -f envs/<spec>`.
- **Compute** — up to 24 CPUs per rule (`star_align` and its
  `star_align_raw`/`star_align_se`/`star_align_se_raw` variants); 8 for
  `fastp_pe`; 4 for `fastp_se` and `star_index`; 1 elsewhere. No per-rule
  memory limits are configured in the workflow; budget RAM for STAR indexing
  and alignment of human data.
- **Disk** — several tens of GB: the GRCh38 STAR index
  (`resources/star_genome`) is ~30 GB, plus BAMs, trimmed reads and conda
  envs.

## Usage

```bash
# 1. Install oxo-flow (see Installation) and, for real runs, conda/mamba.

# 2. Try the local-fixture workflow on the committed tiny fixtures (no
#    Ensembl or biomaRt requests; local fixture reference; STAR index sized
#    for the 320 kb genome). The first run still creates the
#    content-addressed conda environments, so air-gapped hosts must
#    pre-stage them first (see Requirements):
oxo-flow dry-run main.oxoflow --profile tiny
oxo-flow run main.oxoflow --profile tiny

# 3. Real data: override the cohort sheets, raw_dir and (optionally local)
#    references first — see "Run on your own data" below. The default
#    config downloads the real GRCh38 Ensembl reference (~30 GB STAR index)
#    and queries biomaRt. Set both genome_fasta and annotation_gtf to local
#    files to skip the Ensembl downloads, and gene_symbol_map to a local
#    map to skip biomaRt (all three for a fully offline reference/symbol
#    setup). The shipped fixture reads are tiny synthetic data with no
#    meaningful alignment/DE signal against GRCh38.
oxo-flow dry-run main.oxoflow
oxo-flow run main.oxoflow -j 8

# 4. Run a sample-scoped subset for a per-unit target (e.g. trim only the
#    first two units). --samples narrows the declared sample list; for
#    DESeq2 targets the count matrix must cover exactly samples_file, so
#    use -t deseq2 only with the full cohort (see "Run on your own data"):
oxo-flow run main.oxoflow -t fastp_pe --samples first:2
#    Target only the DESeq2 stage (upstream dependencies run if missing):
oxo-flow run main.oxoflow -t deseq2
```

Outputs: `resources/genome.fasta(.gtf)`, `resources/star_genome/`,
`results/trimmed/<unit-key>/…`, `results/star/<unit-key>/…`,
`results/qc/rseqc/…`, `results/qc/multiqc_report.html`,
`results/counts/all[.symbol].tsv`, `results/deseq2/all.rds`,
`results/deseq2/normcounts[.symbol].tsv`,
`results/diffexp/<contrast>.diffexp[.symbol].tsv` (+ MA plots),
`results/pca.<variable>.svg`.

### Run on your own data

The workflow describes each sequencing unit by its composite `unit_key`
(`<sample>-<lane>`, e.g. `A-lane1`) and resolves FASTQs as
`<raw_dir>/<unit_key>_R1.fastq.gz` and `<raw_dir>/<unit_key>_R2.fastq.gz`
(omit `_R2` for single-end units). Example `samples.tsv` (sample conditions)
and `units.tsv` (units, per-unit metadata) files — the shipped
`config/samples.tsv` and `config/units.tsv` sheets, which form a complete
example for the default design:

```tsv
sample_name	treatment_1	treatment_2	jointly_handled
A	untreated	untreated	1
B	untreated	treated	1
C	treated	untreated	1
D	treated	untreated	2
E	treated	treated	2
F	untreated	untreated	1
G	untreated	treated	1
H	treated	treated	2
```

```tsv
unit_key	sample_name	unit_name	fq1	fq2	sra	fastp_adapters	fastp_extra	strandedness
A-lane1	A	lane1	raw/A-lane1_R1.fastq.gz	raw/A-lane1_R2.fastq.gz				yes
A-lane2	A	lane2	raw/A-lane2_R1.fastq.gz	raw/A-lane2_R2.fastq.gz				yes
B-lane1	B	lane1	raw/B-lane1_R1.fastq.gz	raw/B-lane1_R2.fastq.gz				none
C-lane1	C	lane1	raw/C-lane1_R1.fastq.gz	raw/C-lane1_R2.fastq.gz				none
D-lane1	D	lane1	raw/D-lane1_R1.fastq.gz	raw/D-lane1_R2.fastq.gz				reverse
E-lane1	E	lane1	raw/E-lane1_R1.fastq.gz	raw/E-lane1_R2.fastq.gz				reverse
F-lane1	F	lane1	raw/F-lane1_R1.fastq.gz	raw/F-lane1_R2.fastq.gz				yes
G-lane1	G	lane1	raw/G-lane1_R1.fastq.gz	raw/G-lane1_R2.fastq.gz				yes
H-lane1	H	lane1	raw/H-lane1_R1.fastq.gz	raw/H-lane1_R2.fastq.gz				reverse
```

- `samples.tsv` columns are the design variables used by `diffexp_variables`,
  `diffexp_base_levels`, `diffexp_batch_effects`, `diffexp_model`,
  contrasts and PCA (`sample_name` is the join key). Units that belong to
  the same biological sample share a `sample_name`; the count matrix sums
  their technical replicates.
- The default design is `~jointly_handled + treatment_1 * treatment_2`
  (empty `diffexp_model`). DESeq2's `checkFullRank()` rejects any design
  whose model matrix is rank-deficient. For the default design the matrix
  must have full rank (rank 5 for the five columns: intercept,
  `jointly_handled`, `treatment_1`, `treatment_2` and the interaction),
  which requires **both**:
  1. every `treatment_1` × `treatment_2` combination present with
     replication (at least two samples per combination; the shipped sheet
     has two for each of the four combinations), so no main-effect or
     interaction column is all zero; and
  2. `jointly_handled` not collinear (confounded) with the treatment
     terms — it must vary independently enough that its indicator column is
     not a copy of a treatment-column combination. In the shipped sheet
     batch 1 occurs in both untreated and treated samples, so
     `jointly_handled2` is not identical to `treatment_1treated` and the
     matrix has rank 5.
  Replication alone is not sufficient: an 8-sample sheet with two samples
  per treatment combination but `jointly_handled = 1` for all untreated
  samples and `2` for all treated samples has no zero columns yet gives
  `jointly_handled2 == treatment_1treated` (8 samples, 5 model columns,
  rank 4), so `deseq2_init` fails at `checkFullRank()`. Likewise the
  four-sample A–D sheet (untreated/untreated, untreated/treated,
  treated/untreated ×2) has no treated/treated sample, leaving
  `treatment_1treated:treatment_2treated` all zero (4 samples, 5 model
  columns, rank 4). If you use a different sheet, keep all four
  combinations replicated and `jointly_handled` unconfounded, or set
  `diffexp_model` to a formula that is full rank for your samples.
- Preflight the default design matrix for your sample sheet before a full
  run with the base-R helper (same formula construction and releveling as
  `deseq2-init.R`): `Rscript scripts/check-design.R config/samples.tsv`, or
  with a custom formula:
  `Rscript scripts/check-design.R /data/project/samples.tsv '~ treatment_1 + treatment_2'`.
  It prints the design, sample/column counts and rank, and exits non-zero
  when the matrix is rank-deficient (naming zero columns, identical column
  pairs such as `jointly_handled2 == treatment_1treated`, and the
  rank-revealing pivot's linearly dependent columns for collinear columns
  that are not identical to any single column) with guidance to fix the
  sheet or supply a full-rank `diffexp_model`. List arguments are validated
  exactly like `deseq2-init.R` (trailing commas yield an explicit empty
  entry and duplicate `vofs` entries are rejected, so a design the workflow
  rejects can never pass this preflight). Optional trailing arguments are
  `vofs`, `base_levels` and `batch_effects` (matching the `[config]` list
  keys).
- The `fq1`/`fq2` columns are upstream bookkeeping; reads are actually
  resolved from `raw_dir` + `unit_key`. Point `raw_dir` at your FASTQ
  directory and keep each `unit_key` matching the filename prefix.
- `strandedness` accepts `yes` (forward), `reverse` or `none` (unstranded);
  `count_matrix` reads it (with `sample_name`/`unit_name`) from `[config]
  units_file`, not from `[workflow] metadata_file`. Leave per-unit
  `fastp_adapters` / `fastp_extra` empty to use the global defaults; `sra`
  is only used by the `sra_accessions` branch.

**Four places to keep in sync when changing the cohort:**

1. `[config] units_file` — the unit sheet read by `count_matrix`
   (sample/unit/strandedness mapping). The per-unit rules read per-unit
   metadata from `[workflow] metadata_file` below.
2. `[workflow] metadata_file` — the per-unit metadata lookup table
   (`{meta.*}`); it is a `[workflow]` key and **cannot** be overridden on
   the CLI. Point it at your unit sheet in `main.oxoflow`. Per-unit
   `fastp_adapters`, `fastp_extra` and `sra` values are read only from this
   sheet.
3. `[[sample_groups]]` — the sample list for `{sample}` expansion
   (`samples = [...]`); either edit the list in `main.oxoflow` to your unit
   keys, or override per run with `--samples @cohort.tsv`. `cohort.tsv` is a
   TSV with a required `name` and `samples` header and comma-separated unit
   keys; `--samples` replaces the declared sample set.
4. `[config] samples_file` — the condition sheet passed to DESeq2 init.

Example `cohort.tsv` matching the sheets above (save it in the workflow
directory — relative sheet paths resolve against the workflow directory, not
the current directory — or pass an absolute path):

```tsv
name	samples
units	A-lane1,A-lane2,B-lane1,C-lane1,D-lane1,E-lane1,F-lane1,G-lane1,H-lane1
```

`--samples` filters which unit keys expand into per-unit rules and feed
`count_matrix`, whereas `samples_file` supplies the DESeq2 sample rows.
`count_matrix` emits one column per `sample_name` present in the selected
units, and `deseq2_init` requires those columns to match `samples_file`
exactly. Narrowing the cohort therefore means pruning `samples_file` to the
same `sample_name` set and keeping the design estimable (default or custom
`diffexp_model`); otherwise `deseq2_init` fails closed with a coverage
error. For example, selecting only `A-lane1,A-lane2,B-lane1` emits columns
A and B, which fails against the A–H `samples_file` above (`missing in count
matrix: [C, D, E, F, G, H]`).

```bash
# Preview/run with your cohort and local reference files:
oxo-flow dry-run main.oxoflow \
    --samples @cohort.tsv \
    samples_file=/data/project/samples.tsv \
    units_file=/data/project/units.tsv \
    raw_dir=/data/project/reads \
    genome_fasta=/data/ref/genome.fa \
    annotation_gtf=/data/ref/genes.gtf \
    gene_symbol_map=/data/ref/gene_symbol_map.tsv
# replace dry-run with run (put -j 8 before the --samples flag/overrides)
# Note: units_file only feeds count_matrix. Per-unit fastp_adapters /
# fastp_extra and sra values come from [workflow] metadata_file (default
# config/units.tsv), not from units_file, and metadata_file cannot be
# overridden on the CLI — edit main.oxoflow when unit keys or per-unit
# metadata differ.
```

For a permanent setup, also edit `[workflow] metadata_file` and
`[[sample_groups]]` in `main.oxoflow` to point at the same unit sheet/keys.
To run without Ensembl/biomaRt network access, set `genome_fasta` and
`annotation_gtf` to local files (both are needed to skip the Ensembl
downloads) and `gene_symbol_map` to a local map (skips biomaRt); conda
environments must already be pre-staged on air-gapped hosts. For single-end
data set `single_end=true` and provide only `<unit-key>_R1.fastq.gz`. See
`test/fixtures/` and `profiles/tiny.toml` for a complete working example.

### Configuration

#### `[workflow]` keys

| key | default | meaning |
|---|---|---|
| `metadata_file` | `config/units.tsv` | Per-unit metadata sheet consumed as `{meta.<column>}` (first column `unit_key`); `[workflow]` only, not a CLI override. Supplies per-unit `fastp_adapters`/`fastp_extra`/`sra`; keep in sync with `units_file`. |
| `profile_mode` | `override` | Lets `profiles/<name>.toml` replace workflow values (needed for `--profile tiny`); the engine's default `fill` mode cannot replace keys `main.oxoflow` declares. |

#### `[config]` keys

| key | default | allowed / units | notes |
|---|---|---|---|
| `samples_file` | `config/samples.tsv` | path | sample-condition sheet passed to `deseq2_init` (declared input; changing it changes the design and invalidates the rule; columns, sample coverage, base levels and unique names are validated) |
| `units_file` | `config/units.tsv` | path | unit sheet read by `count_matrix` (sample/unit/strandedness mapping); keep `[workflow] metadata_file`, `[[sample_groups]]` and `samples_file` in sync |
| `raw_dir` | `test/fixtures/raw` | directory | FASTQ directory; reads resolved as `<raw_dir>/<unit_key>_R1.fastq.gz` / `_R2.fastq.gz` |
| `ref_species` | `homo_sapiens` | Ensembl species | e.g. `mus_musculus`; changing reference keys invalidates a previously downloaded reference |
| `ref_release` | `114` | Ensembl release (string) | e.g. `114` |
| `ref_build` | `GRCh38` | build label | e.g. `GRCh37`, `GRCm39`; `GRCh37` uses the `grch37/` branch only for release >= 81 |
| `genome_fasta` | (empty) | path | empty = download from Ensembl; local uncompressed FASTA path for offline runs |
| `annotation_gtf` | (empty) | path | empty = download from Ensembl; local GTF path for offline runs |
| `biomart_species` | `hsapiens` | `hsapiens`, `mmusculus`, ... | biomaRt species matching `ref_species` (`homo_sapiens` -> `hsapiens`, `mus_musculus` -> `mmusculus`) |
| `gene_symbol_map` | (empty) | path | empty = query Ensembl biomaRt over the network; a local 2-column TSV (`gene_id<TAB>symbol`) maps symbols offline (unmatched ids dropped; empty symbol keeps gene id) |
| `star_index_extra` | (empty) | STAR flags | extra `genomeGenerate` flags; real genomes use empty (default 14); tiny genomes set e.g. `--genomeSAindexNbases 8` (see `profiles/tiny.toml`) |
| `star_align_extra` | (empty) | STAR flags | extra STAR alignment flags |
| `trimming_activate` | `true` | bool | run fastp trimming; `false` aligns raw reads via `star_align_raw` |
| `single_end` | `false` | bool | single-end units providing only `<unit_key>_R1.fastq.gz`; uses `fastp_se` / `star_align_se` |
| `fastp_adapters` | `--detect_adapter_for_pe` | fastp args | paired-end adapter arguments; per-unit override via the metadata sheet (`[workflow] metadata_file`, default `config/units.tsv`) `fastp_adapters` column (empty cell -> global) |
| `fastp_adapters_se` | (empty) | fastp args | single-end adapter arguments |
| `fastp_extra` | `--trim_poly_x --poly_x_min_len 7 --trim_poly_g --poly_g_min_len 7` | fastp args | extra fastp arguments; per-unit override via the metadata sheet (`[workflow] metadata_file`, default `config/units.tsv`) `fastp_extra` column |
| `sra_accessions` | (empty) | string | non-empty enables the `get_sra` SRA auto-feed for each unit's `sra` column in the metadata sheet (`[workflow] metadata_file`, default `config/units.tsv`); reads land at `<raw_dir>/<unit_key>_R{1,2}.fastq.gz` |
| `bwa_index_activate` | `false` | bool | build a BWA index (`resources/genome.fasta.{amb,ann,bwt,pac,sa}`); no consumer on the default path |
| `genome_faidx_activate` | `false` | bool | build `resources/genome.fasta.fai` with `samtools faidx` |
| `pca_activate` | `true` | bool | run PCA plots (one per `pca_variables` entry) |
| `pca_variables` | `treatment_1,treatment_2,jointly_handled` | comma list | sample-sheet variables; each produces `results/pca.<variable>.svg` |
| `diffexp_variables` | `treatment_1,treatment_2` | comma list | experimental variables in the default design |
| `diffexp_base_levels` | `untreated,untreated` | comma list | base levels matching `diffexp_variables` by position |
| `diffexp_batch_effects` | `jointly_handled` | comma list | batch/effect variables for the default interaction design |
| `diffexp_model` | (empty) | R formula | empty builds upstream default `~<batch_effects> + <vof1> * <vof2>`; non-empty must start with `~` and use variables from `samples_file` and produce a full-rank model matrix for it (DESeq2 `checkFullRank()` rejects rank-deficient designs). Double-quoted on the shell command line: use single quotes for R string literals and avoid shell metacharacters. Stored in the DESeq2 object so `deseq2.R` and PCA use the same design |
| `contrasts` | `treatment_1` | comma list | contrast ids; one `deseq2` scatter instance per id |
| `contrast_variables` | `treatment_1` | comma list | variables matched to `contrasts` by position |
| `contrast_levels` | `treated` | comma list | levels matched to `contrasts` by position |
| `contrast_exprs` | (empty) | semicolon list | upstream string-form R expressions, entry per contrast (single-quoted R strings, no semicolons inside); preserves an empty entry for list-form contrasts |

Notes:

- Comma-separated list arguments (`diffexp_variables`, `diffexp_base_levels`,
  `diffexp_batch_effects`, `contrasts`, `contrast_variables`,
  `contrast_levels`) reject leading, trailing or internal empty entries in
  both `deseq2-init.R` and `deseq2.R`; `contrast_exprs` is
  semicolon-separated and preserves an empty entry to represent a list-form
  contrast.
- Reference provenance: the downloaded URL is recorded in
  `logs/get-genome.source` / `logs/get-annotation.source`; a changed ref
  config, local override or missing provenance marker refetches instead of
  reusing the output or `.part`, and a complete `.part` is resumed without a
  ranged request only when its marker matches the current URL.
- Offline/air-gapped runs: set `genome_fasta` and `annotation_gtf` (both)
  and `gene_symbol_map` to local files; no Ensembl or biomaRt request is
  made. Conda environments are still created on first use, so pre-stage them
  on air-gapped hosts (see Requirements).

## Fidelity

Scope: the **default-parameters main execution path** (upstream `rule all`).
Rows cover every upstream rule; "not ported" rows carry a reason. Where a
tool version differs from upstream, the affected row names the deviation
(currently the biomaRt stack in `gene_2_symbol`). Upstream
rules use snakemake wrappers v7.2.0 (`bio/fastp`, `bio/star/*`,
`bio/multiqc`, `bio/reference/ensembl-*`, `bio/samtools/faidx`,
`bio/bwa/index`, `bio/sra-tools/fasterq-dump`) whose conda pins were carried
over verbatim. Rules that upstream declares but never runs in the default
path (get_sra, fastp_se, bwa_index, genome_faidx) and the alternate
trimming/SE wiring are ported as config-gated rules (see the `when`/flag
notes per row); they appear as `skip` in the default dry-run plan.

| Upstream rule | oxo-flow rule | Tool (version) | Notes |
|---|---|---|---|
| get_genome | `get_genome` | curl 8.14.1 (conda) + Ensembl HTTPS | ensembl-sequence wrapper exact thresholds: primary-assembly URL with toplevel fallback, URLs derived from `ref_species`/`ref_release`/`ref_build` (validated, file-name species capitalised); `grch37/` branch only for GRCh37 with release >= 81; filename `<Species>.<build>.dna...` with `.<release>` suffix only for release <= 75; HTTPS only (upstream also probes FTP); `logs/get-genome.source` records the source; a changed ref config, local override, or missing provenance marker refetches instead of reusing a stale output/.part (complete `.part` resumed only with matching marker); fail-closed strict shell: resumable `.part` (HTTP 416 restart on curl 7.x error and curl 8.x silent-success paths), `gzip -t` + full structural FASTA validation (trailing newline, every record header + sequence) on override/download/existing skip, temp-file + atomic mv, structurally valid existing output kept on rerun |
| get_annotation | `get_annotation` | curl 8.14.1 (conda) + Ensembl HTTPS | ensembl-annotation wrapper exact thresholds: URL derived from `ref_species`/`ref_release`/`ref_build` and fetched over HTTPS (was FTP); `grch37/` branch only for GRCh37 with release >= 81; GRCh37 requests > 87 map the GTF filename to release 87 while keeping the `release-<requested>` directory; `gzip -d` logic; `logs/get-annotation.source` source tracking (changed ref config/local override/missing marker refetches; complete `.part` needs matching marker); same fail-closed validation as `get_genome` plus full structural GTF validation (trailing newline, every non-comment record exactly 9 non-empty tab-separated fields); invalid local overrides are rejected before touching an existing output |
| star_index | `star_index` | STAR 2.7.11b | star/index wrapper verbatim; builds into a staged per-run `mktemp -d work/star_index.*` scratch (outside the engine checkpoint state), validates the sentinel, then swaps the staged index dir into `resources/star_genome` so a failed rebuild preserves an existing good index; strict shell |
| fastp_pe | `fastp_pe` | fastp 1.0.1 | fastp wrapper verbatim (extra + adapters + reads + trimmed + json + html ordering); upstream per-unit `fastp_adapters`/`fastp_extra` lookup() columns → per-unit `{meta.fastp_adapters}`/`{meta.fastp_extra}` from the metadata sheet (`[workflow] metadata_file`, default `config/units.tsv`), with the global `[config] fastp_adapters`/`fastp_extra` as per-unit defaults (empty column → global value, both equal upstream defaults); shell validates primary trimmed R1/R2 (non-empty valid gzip) and JSON/HTML reports (non-empty); optional unpaired/failed outputs may be 0-byte when unused (real fastp 1.0.1 opens them even when empty) and are gzip-checked when non-empty, with stale outputs cleared before the run |
| star_align | `star_align` (+ `star_align_raw`, `star_align_se`, `star_align_se_raw`) | STAR 2.7.11b | star/align wrapper verbatim: `--outSAMtype BAM SortedByCoordinate --quantMode GeneCounts --sjdbGTFfile "<gtf>"` in the upstream extra-string order, `--readFilesCommand gunzip -c`, `--outStd BAM_SortedByCoordinate` to the BAM; STAR runs in a fresh `mktemp -d work/star_align_<sample>.*` scratch (outside the engine checkpoint state) and the ReadsPerGene/SJ/Logs/BAM outputs are validated (non-empty, BAM gzip magic, final STAR log) before being moved into `results/` with `mv -f` under `set -euo pipefail`. Upstream's one rule takes trimmed or raw, one or two reads per sample (get_fq + units.tsv); engine rules have fixed input patterns, so the port makes the 2×2 matrix explicit: PE-trimmed (default), PE-raw (`trimming_activate = false`), SE-trimmed, SE-raw — each gated so exactly one variant is active |
| get_sra | `get_sra` | sra-tools 3.2.1 | fasterq-dump wrapper verbatim (`-x`, tmpdir via `mktemp -d`, log `logs/get-sra/{sample}.log`); per-unit auto-feed ported via the metadata sheet (`[workflow] metadata_file`, default `config/units.tsv`) `sra` column: `{meta.sra}` routes each unit to its own accession, gated on `config.sra_accessions != ''` as the master switch (default empty → skip; upstream triggers per unit from the same column). Deviation: upstream writes uncompressed `sra/{accession}_1.fastq` and get_units_fastqs binds them as inputs; the port gzips into `<raw_dir>/<unit-key>_R{1,2}.fastq.gz` (the raw_dir naming convention) so the trimming/alignment rules consume the reads without per-unit input binding. Strict shell: fasterq-dump failure exits nonzero, the two FASTQs are validated (non-empty, FASTQ header) before gzip, written to temp files and moved into place; the temp dir is removed by an EXIT trap. On engines < 0.17.0 keep the default empty `sra_accessions` — the per-unit auto-feed requires the `{meta.*}` binding (oxo-flow >= 0.17.0) |
| fastp_se | `fastp_se` | fastp 1.0.1 | fastp wrapper verbatim (single-end arg set: `--in1 --out1 --failed_out --json --html`); gated on `single_end && trimming_activate` (default off). Deviation: upstream writes the shared `{sample}-{unit}.json` for both SE and PE; the port names the SE report `{sample}_single.json` because two rules must not share an output file here; shell validates primary trimmed R1 (non-empty valid gzip) and JSON/HTML reports; optional failed output may be 0-byte when unused and is gzip-checked when non-empty |
| rseqc_gtf2bed | `rseqc_gtf2bed` | gffutils 0.13 | gtf2bed.py ported to CLI args; `annotation.db` is `temp_output` (= upstream `temp()`) |
| rseqc_junction_annotation | `rseqc_junction_annotation` | RSeQC 5.0.4 | `junction_annotation.py -q 255 -i <bam> -r <bed> -o <prefix>` verbatim; strict shell, stale outputs cleared, and a missing/empty BED is only materialised as an empty file when the tool log reports `No splice junction found` (zero-junction branch); unexplained missing/empty output fails closed |
| rseqc_junction_saturation | `rseqc_junction_saturation` | RSeQC 5.0.4 | `junction_saturation.py -q 255 ...` verbatim |
| rseqc_stat | `rseqc_stat` | RSeQC 5.0.4 | `bam_stat.py -i <bam> > <out> 2> <log>` verbatim |
| rseqc_infer | `rseqc_infer` | RSeQC 5.0.4 | `infer_experiment.py -r <bed> -i <bam> > <out> 2> <log>` verbatim |
| rseqc_innerdis | `rseqc_innerdis` | RSeQC 5.0.4 | `inner_distance.py -r <bed> -i <bam> -o <prefix>` on a per-rule scratch prefix; only the declared frequency table is moved to `results/qc/rseqc/{sample}.inner_distance_freq.txt`, so the sibling `<prefix>.inner_distance.txt` side output stays in scratch and is cleaned by the EXIT trap. Output-path divergence documented: upstream v3.1.2 declares `{sample}-{unit}.inner_distance_freq.inner_distance.txt` (prefix derived by stripping `.inner_distance.txt`) and leaves the sibling `<prefix>.inner_distance.txt` in its workdir; the port keeps the original `{sample}.inner_distance_freq.txt` contract (MultiQC receives the same distribution) and removes the undeclared side file |
| rseqc_readdis | `rseqc_readdis` | RSeQC 5.0.4 | `read_distribution.py -r <bed> -i <bam>` verbatim |
| rseqc_readdup | `rseqc_readdup` | RSeQC 5.0.4 | `read_duplication.py -i <bam> -o <prefix>` verbatim |
| rseqc_readgc | `rseqc_readgc` | RSeQC 5.0.4 | `read_GC.py -i <bam> -o <prefix>` verbatim |
| multiqc | `multiqc` | MultiQC 1.29 | multiqc wrapper verbatim: parent dirs of all inputs (incl. the junction-annotation log dir), `--no-data-dir --outdir results/qc --filename multiqc_report`; strict shell clears stale report, fails on nonzero exit, and validates a non-empty HTML report. (In upstream's `rule all` — ported, not excluded.) |
| count_matrix | `count_matrix` | pandas 2.3.2 | count-matrix.py logic identical (strandedness column pick: 0-based pandas column 1/2/3 = STAR ReadsPerGene.out.tab file columns 2/3/4 for none/yes/reverse, sample naming, `groupby(...).sum()` collapse of technical replicates); unit→(sample, strandedness) mapping read from `config.units_file` (default `config/units.tsv`) instead of snakemake params; fail-closed validation (units columns/duplicate keys, input/gene ids, numeric non-negative counts), stale output cleared, staged + atomic replace |
| gene_2_symbol | `gene_2_symbol_counts` / `gene_2_symbol_normcounts` / `gene_2_symbol_diffexp` | biomaRt 2.62.0, r-tidyverse 2.0.0, r-dbplyr 2.5.0, r-cli 3.6.5 | upstream is one wildcard-generic rule over `{prefix}`; the port makes the three call sites explicit (oxo-flow has no arbitrary `{prefix}` wildcard). `{contrast}` variant scatters per contrast. **Deviation:** upstream v3.1.2's `workflow/envs/biomart.yaml` declares only `bioconductor-biomart =2.68` and uses auto mirror selection with `version=`; the port pins biomaRt 2.62.0 plus explicit r-tidyverse 2.0.0, r-dbplyr 2.5.0 and r-cli 3.6.5 with a mirror fallback (see the script header). Port extension: `config.gene_symbol_map` (default empty = biomaRt unchanged) reads a local `gene_id<TAB>symbol` TSV offline, preserving the merge/empty-symbol semantics (no env change); the offline path loads base R only. Script validates input/gene column, clears stale output and writes atomically |
| deseq2_init | `deseq2_init` | DESeq2 1.46.0 | deseq2-init.R logic identical (relevel base levels, batch-effect factors, default interaction model, `rowSums>1` filter, normalized counts); config values passed as CLI args. `config.samples_file` is a declared input and passed as the samples-sheet argument; `config.diffexp_model` is passed shell-quoted as the design-model argument so custom formulas reach R. Fail-closed validation (file existence, sample-sheet columns/duplicates/sample coverage, base levels/batch effects, formula parse + variable presence), comma-separated list args reject trailing/leading/internal empty entries (same preserving-empty splitter as deseq2.R), stale output clearing, staged atomic outputs |
| pca | `pca` scatter over `pca_variables` (default instances `pca_treatment_1` / `pca_treatment_2` / `pca_jointly_handled`) | DESeq2 1.46.0 | plot-pca.R (`rlog(blind=FALSE)`, `plotPCA(intgroup=variable)`); one scatter rule over `config.pca_variables` entries (engine >= 0.17 substitutes `{variable}` in the script field), so changing `pca_variables` changes the generated `results/pca.<variable>.svg` rules; gated by `pca_activate`; script validates the RDS/variable, clears stale output and writes atomically |
| deseq2 | `deseq2` | DESeq2 1.46.0, r-ashr 2.2_63 | deseq2.R logic identical (list-form contrast = vof + level + base_level, ashr `lfcShrink`, `order(padj)`, MA plot); string-form contrasts ported via `contrast_exprs` (semicolon-joined R expressions parallel to `contrasts`, e.g. `list(c('a_vs_b', ...))`, evaluated `eval(parse(text = ...))` verbatim like upstream; entries must use single-quoted R strings and no semicolons; semicolon lists preserve an empty entry for list-form contrasts, while comma lists reject trailing/leading/internal empty entries); one instance per `contrasts` entry. Each instance resolves its `contrast_variables`/`contrast_levels` entry by contrast-id position so multi-contrast configs work; validates list lengths, contrast-id membership, contrast expression evaluation, and that a list-form contrast variable is present in the fitted design formula; clears stale outputs and writes atomically |
| bwa_index | `bwa_index` | bwa 0.7.19 | bwa/index wrapper verbatim: `-b <size/10 MB, clamped to [10, 51200]>M -p resources/genome.fasta` (the wrapper's block-size formula, replicated with `wc -c` + shell arithmetic), outputs `resources/genome.fasta.{amb,ann,bwt,pac,sa}`; strict shell stages the run in `work/bwa_index.*`, validates all five non-empty outputs and installs them atomically; gated on `bwa_index_activate` (default off — upstream `rule all` never requests it; snakemake lazy evaluation vs oxo-flow runs every rule) |
| genome_faidx | `genome_faidx` | samtools 1.22 | `samtools faidx -o <tmp> resources/genome.fasta` → `resources/genome.fasta.fai`; strict shell stages via `-o`, validates a non-empty 5-column FAI, clears stale output and moves atomically; gated on `genome_faidx_activate` (same reasoning as bwa_index) |
| report/ (`report/*.rst`) | captions ported | `report = "…"` | The per-rule `.rst` captions (fastp, pca, diffexp, ma) are ported as static `report` annotations on the report()-wrapped rules (`fastp_pe`, `fastp_se`, `pca` (3 default instances), `deseq2`), rendered by the engine's rule-captions report section (oxo-flow >= 0.17.0; older engines ignore the key; upstream jinja wildcards cannot be interpolated, so the fastp caption notes the composite `{sample}` = `<sample>-<unit>` in words). The workflow-level `report:` directive (`workflow.rst`) and the sphinx-based `snakemake --report` HTML book (self-contained, figures embedded, categories/subcategories/labels) are not ported |
| trimming.activate = False rewiring | `star_align_raw` / `star_align_se_raw` | STAR 2.7.11b | upstream then feeds raw reads to star_align; ported as explicit variants gated on `!trimming_activate` |
| edger / kallisto / trimgalore | n/a | — | not present in upstream v3.1.2 (fastp is the trimmer, DESeq2 the DE tool) |

**Port-level conventions** (config-shape deviations, commands unchanged):
upstream wildcards are `(sample, unit)`; the port fans out over one composite
`{sample}` = `<sample>-<unit>` (e.g. `A-lane1`), so output paths are
byte-identical to upstream (`results/trimmed/A-lane1/A-lane1_R1.fastq.gz`,
`results/star/A-lane1/...`). Nested upstream config (`diffexp.*`, `ref.*`,
`trimming.activate`, `pca.*`) is flattened into flat `[config]` keys with the
same defaults (see `main.oxoflow` header). The upstream `config/samples.tsv`
demo sheet ships with the port, extended with replicate units F/G/H so every
treatment combination has ≥2 samples (a DESeq2 run requirement): 8 samples
(A–H), 9 units (A-lane1, A-lane2, B–H lane1). Raw reads live at
`<raw_dir>/<unit-key>_R1.fastq.gz` / `_R2.fastq.gz` (`[config] raw_dir`
defaults to `test/fixtures/raw/`, the coherent synthetic fixture kit, so the
dry-run resolves every input; point it at your data, e.g. `raw_dir = "raw"`).
The committed `test/fixtures/raw/` reads are synthetic (400 genes on a
320 kb genome, two treatment levels — 4000 read pairs per unit across 9
units, reads drawn from the transcripts with ~17% spliced pairs — 50% of
draws from the 134/400 two-exon genes) and are coherent with the tiny
committed reference in `test/fixtures/reference/`.
`test/fixtures/raw-synthetic/` is a symlink alias of `test/fixtures/raw/`
(kept as a compatible alias); there is no separate duplicate copy.
Because the default config leaves `genome_fasta`/`annotation_gtf` empty, a
default full run downloads the real GRCh38 Ensembl reference, against which
these tiny synthetic reads have no meaningful alignment/DE signal. For a
tiny end-to-end run WITH real alignment/DE signal, point the config at the
local reference kit: `genome_fasta =
"test/fixtures/reference/genome.fa"`, `annotation_gtf =
"test/fixtures/reference/genes.gtf"` (`raw_dir` already defaults to
`test/fixtures/raw`; `test/fixtures/raw-synthetic` resolves to the same
files). That kit also includes the synthetic offline symbol map
`test/fixtures/reference/gene_symbol_map.tsv` (`g1`–`g400` →
`SYN1`–`SYN400`, not real gene symbols) for `gene_symbol_map =
"test/fixtures/reference/gene_symbol_map.tsv"`.
The shipped `profiles/tiny.toml` profile sets those fixture paths
(`raw_dir`, `genome_fasta`, `annotation_gtf`, `gene_symbol_map`) and makes
the tiny-genome STAR index sizing explicit:
`star_index_extra = "--genomeSAindexNbases 8"` (STAR's recommended
`min(14, log2(320000)/2 - 1) = 8`). Run `oxo-flow run main.oxoflow
--profile tiny` (or `dry-run --profile tiny`) for the offline fixture
workflow; without the override STAR's default 14 warns that the 320 kb
genome is too short and writes a ~1.5 GB `SAindex`, while 8 writes ~373 KB.
The default `star_index_extra = ""` is unchanged for real genomes.
Upstream demo-data FASTQ paths (`A.1.fq.gz` etc.) were renamed to this
convention — data-path substitution only. `config/units.tsv` keeps the
upstream columns (`sample_name`, `unit_name`, `fq1`, `fq2`, `sra`,
`strandedness`, `fastp_adapters`, `fastp_extra`) and adds a leading
`unit_key` column holding the composite `{sample}` wildcard values
(`A-lane1`, …) — the sheet doubles as the workflow's metadata table
(`[workflow] metadata_file`): `{meta.sra}`, `{meta.fastp_adapters}` and
`{meta.fastp_extra}` resolve per unit, and an empty per-unit cell falls back
to the global config defaults (upstream `lookup()` semantics).

## Test

```bash
bash test/run.sh
# Local: OXO=/path/to/oxo-flow PYTHON=python3 RSCRIPT=Rscript bash test/run.sh
```

The suite runs `validate`, `lint`, a default-config `dry-run` and `debug`
(asserting expanded shells contain no literal placeholders), then offline
checks that execute rendered shells and scripts with deterministic stubs:
reference URL derivation and fail-fast invalid ref values (default
release-114 GRCh38 plus alternate species/release/build boundaries and
toplevel fallback), download source-provenance and `.part` resume/fail-closed
behavior, bwa index and samtools faidx, fastp PE/SE (per-unit metadata and
literal-placeholder fallbacks, optional unpaired/failed outputs), all four
STAR alignment wiring variants, SRA download header validation, all eight
RSeQC tools (including the zero-junction log-gated branch), MultiQC report
validation and stale-output cleanup, config wiring and the gate matrix via
dry-run overrides (including `profiles/tiny.toml` with local fixture paths and
`--genomeSAindexNbases 8`), README example checks (the documented sheets,
`cohort.tsv` and quickstart commands run through the engine dry-run and the
actual Python/R scripts, including full-rank model-matrix guards for the
shipped, confounded-batch and old A-D sheets and tests for the
`scripts/check-design.R` preflight), environment exact-pin/container
checks, and real
numeric/fixture checks for `scripts/count-matrix.py`, `scripts/gtf2bed.py`
and the R scripts with base-R stubs. When a real `STAR` binary
(`STAR=/path/to/STAR` or on `PATH`) or real `DESeq2`/`ashr` packages are
available, the optional tiny-profile index and numeric DESeq2 checks execute;
otherwise those blocks print `SKIP`.

Requirements: `bash`, `python3` with `pandas` (workflow pin 2.3.2; CI
installs `pandas==2.3.2` and `gffutils==0.13`), and `Rscript` (base R is
enough for the stub checks). CI pins the oxo-flow v0.38.0 versioned release
asset with its SHA-256 and runs the same script.

## Source

Upstream: **[snakemake-workflows/rna-seq-star-deseq2](https://github.com/snakemake-workflows/rna-seq-star-deseq2)**
@ `v3.1.2` (sha
`b9617cfe8945b5747a0e93ef3b94833807c844c7`), MIT license, Copyright (c) 2017
Johannes Köster. Created 2026-08-15; last synced with upstream at `v3.1.2` (2026-11-17); this
workflow may lag behind newer upstream releases. Upstream attribution and license details in
[NOTICE.md](NOTICE.md).

## License

Apache-2.0. Copyright (c) 2026 oxo-flow-community. This workflow is derived
from snakemake-workflows/rna-seq-star-deseq2, which is distributed under the
MIT license (see [LICENSE.upstream](LICENSE.upstream)); full attribution in
[NOTICE.md](NOTICE.md).
