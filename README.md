# oxo-flow-rnaseq-star-deseq2 — RNA-seq: STAR alignment, DESeq2 differential expression and QC

<!-- oxo-flow-badges:start -->
[![oxo-flow](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/oxo-flow-community/oxo-flow-community.github.io/status/badges/oxo-flow-rnaseq-star-deseq2-rating.json&cacheSeconds=300)](https://oxo-flow-community.github.io/status/)
[![live](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/oxo-flow-community/oxo-flow-community.github.io/status/badges/oxo-flow-rnaseq-star-deseq2-live.json&cacheSeconds=300)](https://oxo-flow-community.github.io/status/)
[![upstream](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/oxo-flow-community/oxo-flow-community.github.io/status/badges/oxo-flow-rnaseq-star-deseq2-upstream.json&cacheSeconds=300)](https://oxo-flow-community.github.io/status/)
<!-- oxo-flow-badges:end -->

[![CI](https://github.com/oxo-flow-community/oxo-flow-rnaseq-star-deseq2/actions/workflows/ci.yml/badge.svg)](https://github.com/oxo-flow-community/oxo-flow-rnaseq-star-deseq2/actions/workflows/ci.yml)
[![License](https://img.shields.io/badge/license-Apache%202.0-blue.svg)](LICENSE)

> ⇄ Official port of [`snakemake-workflows/rna-seq-star-deseq2`](https://github.com/snakemake-workflows/rna-seq-star-deseq2) @ `v3.1.2` — same tools, same versions, same commands. Part of the [oxo-flow-community catalog](https://oxo-flow-community.github.io/).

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
  https://github.com/Traitome/oxo-flow/releases/latest/download/oxo-flow-latest-x86_64-unknown-linux-gnu.tar.gz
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
  `config/units.tsv` columns (empty cells fall back to the global
  `[config]` values). The repo ships tiny demo fixtures at
  `test/fixtures/raw/` so the dry-run resolves every input; point `raw_dir`
  at your own data (e.g. `raw_dir = "raw"` in `main.oxoflow`).
- **Reference data** — none to download manually: the Ensembl reference
  genome FASTA (primary assembly with toplevel fallback) and annotation GTF
  (default GRCh38, release 114) are fetched automatically at run time over
  HTTPS from `https://ftp.ensembl.org/pub/release-<release>/...`, with the
  URLs derived from `ref_species`/`ref_release`/`ref_build` (e.g.
  `mus_musculus`/`114`/`GRCm39` for mouse); invalid values fail fast. Build
  `GRCh37` follows the upstream ensembl wrappers (v7.2.0) exact thresholds:
  the `/pub/grch37/` branch is used only when `ref_release >= 81`; genome
  filenames append `.<release>` only for `ref_release <= 75` (e.g. release
  75 uses
  `/pub/release-75/fasta/homo_sapiens/dna/Homo_sapiens.GRCh37.75.dna.primary_assembly.fa.gz`);
  annotation keeps the requested `release-<ref_release>` directory while
  mapping GRCh37 requested releases > 87 to GTF filename release 87 (e.g.
  release 114 uses
  `/pub/grch37/release-114/gtf/homo_sapiens/Homo_sapiens.GRCh37.87.gtf.gz`,
  release 87 uses `.../grch37/release-87/.../Homo_sapiens.GRCh37.87.gtf.gz`,
  release 75 uses `.../release-75/.../Homo_sapiens.GRCh37.75.gtf.gz`).
  Legacy GRCh37 combinations (for example release 76-81) are constructed
  with the same upstream-derived paths even where Ensembl's archive returns
  HTTP 404; the port mirrors upstream instead of inventing alternate names.
  Manual HTTP checks against `ftp.ensembl.org` on 2026-12-19 returned 200
  for the default release-114 GRCh38 genome/annotation, GRCh37 release
  114/87/75 genome+annotation paths, and 404 for the upstream-derived
  release-80 path (Ensembl's grch37 release-80 archive has no fasta/gtf
  tree; other legacy releases vary, e.g. release 76-81 return 404 while
  release 82 GTF, 83/84/86 genome and 85/87+ genome+GTF are present). Set
  `biomart_species` to match when changing species (`homo_sapiens` ->
  `hsapiens`, `mus_musculus` -> `mmusculus`). `gene_2_symbol` queries
  Ensembl biomaRt by default — **network access required** for both. For
  offline runs, point `genome_fasta` / `annotation_gtf` at local files and
  set `gene_symbol_map` to a local symbol map (see Configuration); the
  committed synthetic fixture map is `test/fixtures/reference/gene_symbol_map.tsv`.
- **Tools** — conda environments, all exact-pinned (`envs/*.yaml`): STAR
  2.7.11b, fastp 1.0.1, RSeQC 5.0.4, gffutils 0.13, pandas 2.3.2, MultiQC
  1.29, DESeq2 1.46.0 (r-stringr 1.5.1, r-ashr 2.2_63), biomaRt 2.62.0
  (r-tidyverse 2.0.0, r-dbplyr 2.5.0, r-cli 3.6.5), sra-tools 3.2.1, bwa
  0.7.19, samtools 1.22, curl 8.14.1 (reference downloads). Requires
  conda/mamba to create them.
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
# 1. install oxo-flow (see Requirements)
# 2. prepare data: <raw_dir>/<unit-key>_R1.fastq.gz / _R2.fastq.gz per config/units.tsv
#    (raw_dir defaults to test/fixtures/raw — the tiny committed fixtures;
#    point it at your own data, e.g. raw_dir = "raw", in main.oxoflow)
# 3. preview the plan
oxo-flow dry-run main.oxoflow
# 4. run (downloads the Ensembl reference, then aligns and analyzes)
oxo-flow run main.oxoflow -j 8
# 4b. offline end-to-end run on the committed tiny fixtures:
oxo-flow run main.oxoflow --profile tiny
# 5. run a subset (e.g. just the final DESeq2 contrast)
oxo-flow run main.oxoflow -t deseq2 --samples first:2
```

Outputs (identical to upstream): `resources/genome.fasta(.gtf)`,
`resources/star_genome/`, `results/trimmed/<unit-key>/…`,
`results/star/<unit-key>/…`, `results/qc/rseqc/…`,
`results/qc/multiqc_report.html`, `results/counts/all[.symbol].tsv`,
`results/deseq2/all.rds`, `results/deseq2/normcounts[.symbol].tsv`,
`results/diffexp/<contrast>.diffexp[.symbol].tsv` (+ MA plots),
`results/pca.<variable>.svg`.

Configuration lives in the `[config]` section of `main.oxoflow`:
`samples_file` is a declared input of `deseq2_init` and is passed to
`deseq2-init.R` (overriding it changes the DESeq2 sample sheet/design and
invalidates the rule; the script validates existence, columns, sample
coverage, base levels and unique sample names before running).
`units_file` points `count_matrix` at the unit sheet; the unit sheet's
per-unit metadata lookup (`[workflow] metadata_file`) and the
`[[sample_groups]]` sample list are declared separately, so keep them in
sync when changing the unit sheet. `raw_dir` points at your FASTQ directory.
`diffexp_variables` / `diffexp_base_levels` / `diffexp_batch_effects` and
`diffexp_model` drive `deseq2-init.R`: `diffexp_model` is the design
formula (empty builds the upstream default
`~<batch_effects> + <vof1> * <vof2>`; a non-empty value such as
`~ jointly_handled + treatment_1 + treatment_2` must be a parseable R
formula starting with `~` whose variables exist in the sample sheet; it is
double-quoted on the shell command line, so use single quotes for R string
literals inside the formula and avoid shell metacharacters) and is stored
in the saved DESeq2 object so `deseq2.R` and the PCA rules use the same
design. `contrasts` / `contrast_variables` / `contrast_levels` drive
the `deseq2` scatter rule (one instance per contrast id; the parallel
variable/level entries are matched to each contrast by position and
`contrast_exprs` adds upstream-style string-form contrasts, one
semicolon-joined entry per contrast or empty for all list-form).
Comma-separated list arguments (`diffexp_variables`,
`diffexp_base_levels`, `diffexp_batch_effects`, `contrasts`,
`contrast_variables`, `contrast_levels`) reject leading, trailing, or
internal empty entries in both `deseq2-init.R` and `deseq2.R`;
`contrast_exprs` (semicolon-separated) deliberately preserves an empty
entry to represent a list-form contrast.
`pca_variables` drives the `pca` scatter rule (one
`results/pca.<variable>.svg` per entry) and `pca_activate` /
`trimming_activate` toggle the PCA and trimming rules.
`ref_species` / `ref_release` / `ref_build` derive the Ensembl genome
(primary-assembly + toplevel fallback) and annotation HTTPS URLs using the
upstream wrapper thresholds described under Reference data — defaults render
the release-114 GRCh38 URLs byte-for-byte and changing them invalidates a
previously downloaded reference. The downloaded URL is recorded
in `logs/get-genome.source` / `logs/get-annotation.source`; an existing
reference or `.part` with no provenance marker is treated as unknown and
refetched (then stamped), and a complete `.part` is resumed without a ranged
request only when its marker matches the current URL.
The non-default branches are gated flags, all off by default: `single_end`
(single-end units, which provide only `<unit-key>_R1.fastq.gz`),
`sra_accessions` (master switch for the `get_sra` SRA auto-feed — any
non-empty value enables the per-unit download; each unit's accession comes
from the `sra` column of `config/units.tsv` via the `{meta.sra}` binding, and
reads land at `<raw_dir>/<unit-key>_R{1,2}.fastq.gz`), `bwa_index_activate`
and `genome_faidx_activate` (index rules with no consumer in the default
path). See the fidelity notes below for how these map to the upstream config.

`gene_symbol_map` (default empty) selects how the three `gene_2_symbol_*`
rules annotate symbols. Empty keeps the upstream behaviour: query Ensembl
biomaRt over the network. Set it to a local two-column TSV with header
`gene_id<TAB>symbol` to map gene ids to symbols offline with no network
requests; unmatched gene ids are dropped and an empty symbol keeps the gene
id (the same merge/fallback semantics as the biomaRt path). The committed
`test/fixtures/reference/gene_symbol_map.tsv` is **synthetic test data**
(gene ids `g1`–`g400` mapped to `SYN1`–`SYN400`, not real gene symbols) for
the shipped fixture kit.

## Source

Upstream: **[snakemake-workflows/rna-seq-star-deseq2](https://github.com/snakemake-workflows/rna-seq-star-deseq2)**
@ `v3.1.2` (sha
`b9617cfe8945b5747a0e93ef3b94833807c844c7`), MIT license, Copyright (c) 2017
Johannes Köster. Created 2026-08-15; last synced with upstream at `v3.1.2` (2026-11-17); this
workflow may lag behind newer upstream releases. Upstream attribution and license details in
[NOTICE.md](NOTICE.md).

## Fidelity

Scope: the **default-parameters main execution path** (upstream `rule all`).
Rows cover every upstream rule; "not ported" rows carry a reason. Upstream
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
| fastp_pe | `fastp_pe` | fastp 1.0.1 | fastp wrapper verbatim (extra + adapters + reads + trimmed + json + html ordering); upstream per-unit `fastp_adapters`/`fastp_extra` lookup() columns → per-unit `{meta.fastp_adapters}`/`{meta.fastp_extra}` from the units sheet (`config/units.tsv`), with the global `[config] fastp_adapters`/`fastp_extra` as per-unit defaults (empty column → global value, both equal upstream defaults); shell validates primary trimmed R1/R2 (non-empty valid gzip) and JSON/HTML reports (non-empty); optional unpaired/failed outputs may be 0-byte when unused (real fastp 1.0.1 opens them even when empty) and are gzip-checked when non-empty, with stale outputs cleared before the run |
| star_align | `star_align` (+ `star_align_raw`, `star_align_se`, `star_align_se_raw`) | STAR 2.7.11b | star/align wrapper verbatim: `--outSAMtype BAM SortedByCoordinate --quantMode GeneCounts --sjdbGTFfile "<gtf>"` in the upstream extra-string order, `--readFilesCommand gunzip -c`, `--outStd BAM_SortedByCoordinate` to the BAM; STAR runs in a fresh `mktemp -d work/star_align_<sample>.*` scratch (outside the engine checkpoint state) and the ReadsPerGene/SJ/Logs/BAM outputs are validated (non-empty, BAM gzip magic, final STAR log) before being moved into `results/` with `mv -f` under `set -euo pipefail`. Upstream's one rule takes trimmed or raw, one or two reads per sample (get_fq + units.tsv); engine rules have fixed input patterns, so the port makes the 2×2 matrix explicit: PE-trimmed (default), PE-raw (`trimming_activate = false`), SE-trimmed, SE-raw — each gated so exactly one variant is active |
| get_sra | `get_sra` | sra-tools 3.2.1 | fasterq-dump wrapper verbatim (`-x`, tmpdir via `mktemp -d`, log `logs/get-sra/{sample}.log`); per-unit auto-feed ported via the units sheet `sra` column: `{meta.sra}` routes each unit to its own accession, gated on `config.sra_accessions != ''` as the master switch (default empty → skip; upstream triggers per unit from the same column). Deviation: upstream writes uncompressed `sra/{accession}_1.fastq` and get_units_fastqs binds them as inputs; the port gzips into `<raw_dir>/<unit-key>_R{1,2}.fastq.gz` (the raw_dir naming convention) so the trimming/alignment rules consume the reads without per-unit input binding. Strict shell: fasterq-dump failure exits nonzero, the two FASTQs are validated (non-empty, FASTQ header) before gzip, written to temp files and moved into place; the temp dir is removed by an EXIT trap. On engines < 0.17.0 keep the default empty `sra_accessions` — the per-unit auto-feed requires the `{meta.*}` binding (oxo-flow >= 0.17.0) |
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
| count_matrix | `count_matrix` | pandas 2.3.2 | count-matrix.py logic identical (strandedness column pick: 0-based pandas column 1/2/3 = STAR ReadsPerGene.out.tab file columns 2/3/4 for none/yes/reverse, sample naming, `groupby(...).sum()` collapse of technical replicates); unit→(sample, strandedness) mapping read from `config/units.tsv` instead of snakemake params; fail-closed validation (units columns/duplicate keys, input/gene ids, numeric non-negative counts), stale output cleared, staged + atomic replace |
| gene_2_symbol | `gene_2_symbol_counts` / `gene_2_symbol_normcounts` / `gene_2_symbol_diffexp` | biomaRt 2.62.0, r-tidyverse 2.0.0 | upstream is one wildcard-generic rule over `{prefix}`; the port makes the three call sites explicit (oxo-flow has no arbitrary `{prefix}` wildcard). `{contrast}` variant scatters per contrast. **Deviation (v3.1.2 sync):** upstream PR #105 replaced the manual mirror loop with biomaRt 2.68 auto mirror selection + `version=`; the port keeps the live-verified 2.62.0 pin + WAF fallback (issues #7/#10) — see the script header. Port extension: `config.gene_symbol_map` (default empty = biomaRt unchanged) reads a local `gene_id<TAB>symbol` TSV offline, preserving the merge/empty-symbol semantics (no env change); the offline path no longer loads biomaRt/tidyverse/cli (base R only). Script validates input/gene column, clears stale output and writes atomically |
| deseq2_init | `deseq2_init` | DESeq2 1.46.0 | deseq2-init.R logic identical (relevel base levels, batch-effect factors, default interaction model, `rowSums>1` filter, normalized counts); config values passed as CLI args. `config.samples_file` is a declared input and passed as the samples-sheet argument (previously hardcoded `config/samples.tsv`); `config.diffexp_model` is passed shell-quoted as the design-model argument (previously a literal empty string, so custom formulas never reached R). Fail-closed validation (file existence, sample-sheet columns/duplicates/sample coverage, base levels/batch effects, formula parse + variable presence), comma-separated list args reject trailing/leading/internal empty entries (same preserving-empty splitter as deseq2.R), stale output clearing, staged atomic outputs |
| pca | `pca` scatter over `pca_variables` (default instances `pca_treatment_1` / `pca_treatment_2` / `pca_jointly_handled`) | DESeq2 1.46.0 | plot-pca.R (`rlog(blind=FALSE)`, `plotPCA(intgroup=variable)`); one scatter rule over `config.pca_variables` entries (engine >= 0.17 substitutes `{variable}` in the script field), so changing `pca_variables` changes the generated `results/pca.<variable>.svg` rules; gated by `pca_activate`; script validates the RDS/variable, clears stale output and writes atomically |
| deseq2 | `deseq2` | DESeq2 1.46.0, r-ashr 2.2_63 | deseq2.R logic identical (list-form contrast = vof + level + base_level, ashr `lfcShrink`, `order(padj)`, MA plot); string-form contrasts ported via `contrast_exprs` (semicolon-joined R expressions parallel to `contrasts`, e.g. `list(c('a_vs_b', ...))`, evaluated `eval(parse(text = ...))` verbatim like upstream; entries must use single-quoted R strings and no semicolons; semicolon lists preserve an empty entry for list-form contrasts, while comma lists reject trailing/leading/internal empty entries); one instance per `contrasts` entry. Multi-contrast fix: each instance resolves its `contrast_variables`/`contrast_levels` entry by its contrast-id position (previously the comma-joined lists were passed whole, breaking multi-contrast configs); validates list lengths, contrast-id membership, contrast expression evaluation, and that a list-form contrast variable is present in the fitted design formula; clears stale outputs and writes atomically |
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
(kept for existing command lines); there is no separate duplicate copy.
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
```

Runs `validate`, `lint`, a dry-run with the default config and offline checks
(no network): expanded shells contain no literal placeholders and carry the
expected strict-mode / work-scratch conventions; download shells fail closed
on stub curl/gzip failures without leaving truncated outputs; fixture
units/strandedness/reference/README truth agrees and the committed fixtures
are deterministic. Additional offline checks use deterministic boundary stubs
and the pinned dry-run plan to cover:

- reference URL derivation from `ref_species`/`ref_release`/`ref_build`
  (default release-114 GRCh38 + alternate species/release/build + toplevel
  fallback + exact upstream thresholds: release <= 75 filename suffix,
  `grch37/` branch only for GRCh37 release >= 81, annotation GRCh37 release
  87 filename mapping with requested release directory; boundary cases
  75/76/80/81/86/87/88/114), fail-fast invalid ref values, HTTPS annotation
  download, and source-provenance refetch of changed/missing-marker outputs
  and `.part` files;
- executed shell branches for bwa index, samtools faidx, fastp PE/SE
  (including per-unit metadata and literal-placeholder fallbacks, real fastp
  0-byte optional unpaired/failed output modeling, and a mutation reverting
  to non-empty-optional validation), all four
  STAR alignment wiring variants, SRA download header validation, all seven
  RSeQC tools (zero-junction log-gated branch, invalid PDF/empty output),
  MultiQC report validation and stale-output cleanup;
- config wiring and the gate matrix via dry-run overrides (`samples_file`
  including the committed alternate manifest `test/fixtures/samples_alt.tsv`,
  `diffexp_model`, `pca_variables`, `pca_activate`, `trimming_activate`,
  `single_end`, `bwa_index_activate`, `genome_faidx_activate`,
  multi-contrast lists, and a temporary metadata workflow for `get_sra` and
  fastp per-unit values), env exact-pin/container sweep, metadata/README
  claims, and mutation self-tests that revert each fix and assert the checks
  fail;
- the tiny-fixture profile (`profiles/tiny.toml`) via dry-run:
  `profile_mode = "override"`, local reference overrides, and
  `--genomeSAindexNbases 8`; a mutation removing `profile_mode` shows the
  overrides disappear under the default fill mode. The `star_index` rule
  validates all core generated index files
  (`genomeParameters.txt`, `Genome`, `SA`, `SAindex`, `chrNameLength.txt`,
  `sjdbInfo.txt`) with stub partial-index and old-sentinel-only mutation
  cases. When a real `STAR` binary is available (`STAR=/path/to/STAR` or on
  `PATH`), the tiny profile executes get_genome/get_annotation/star_index
  and asserts the generated index files, `genomeSAindexNbases 8`, and a
  small `SAindex`; otherwise that block prints `SKIP` (CI has no STAR
  binary);
- script-field quoting/argv wiring with stub `Rscript`/`python` (the static
  quote scanner is comment-aware, handles escaped quotes and single-quoted
  regions, accepts double- or single-quoted placeholder spans, and lexes
  `$(...)` as its own shell context so outer double quotes do not cover the
  substitution interior; self-tests cover unquoted/quoted placeholders inside
  `$()`, nested `$()`, `)#` literal text, comments after `$()`, escaped and
  single quotes with embedded double quotes, with mutation self-tests
  reverting inner-`$()` handling or single-quote skipping caught), and
  expansion of the `debug` shell parser keeping first lines, blank lines and
  `  Word:` shell text;
- real `scripts/count-matrix.py` and `scripts/gtf2bed.py` numeric/fixture
  checks. The interpreter in `$PYTHON` must provide `pandas` for the
  count-matrix block (the workflow pin is `pandas=2.3.2` in
  `envs/pandas.yaml`; CI installs `pandas==2.3.2`) and `gffutils` for
  gtf2bed (`gffutils==0.13` in CI). The technical-replicate collapse avoids
  the pandas-3-removed `DataFrame.groupby(axis=...)` API: checks cover a
  non-adjacent replicate unit order, a static guard against `groupby(axis=)`
  with a reverted-logic mutation, and a runtime mutation asserting the old
  call fails under pandas 3 while the transpose
  `groupby(level=0, sort=False)` works on both pandas 2 and 3;
- R script branch checks using deterministic stub packages (base R only) and,
  when real `DESeq2`/`ashr` are available, real numeric DESeq2 checks of
  normalized counts, `samples_file`/`diffexp_model` result differences,
  multi-contrast indexing, string-form contrasts (including mixed
  string-form/list-form `contrast_exprs` with trailing/leading empty entries)
  and PCA outputs; comma-separated list args reject trailing/leading/internal
  empty entries in both deseq2-init.R and deseq2.R (with a mutation reverting
  deseq2-init's splitter to naive `strsplit` caught).

CI pins the oxo-flow v0.38.0 versioned release asset with its SHA-256 and
runs the same script with `PYTHON` providing the pinned `pandas==2.3.2` and
`gffutils==0.13`. Real DESeq2/ashr numeric checks and the real-STAR
tiny-profile block print `SKIP` on the CI runner (only base R is installed
and STAR is not in CI); everything else executes.

## License

Apache-2.0. Copyright (c) 2026 oxo-flow-community. This workflow is derived
from snakemake-workflows/rna-seq-star-deseq2, which is distributed under the
MIT license (see [LICENSE.upstream](LICENSE.upstream)); full attribution in
[NOTICE.md](NOTICE.md).
