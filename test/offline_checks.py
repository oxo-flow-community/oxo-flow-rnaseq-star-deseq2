#!/usr/bin/env python3
"""Offline acceptance checks for oxo-flow-rnaseq-star-deseq2.

Called by test/run.sh (no network, no conda environments, no real STAR):
- rendered debug shells contain no literal wildcards;
- strict-mode / work-scratch conventions on download, SRA, STAR and MultiQC rules;
- fixture truth agrees across config/units.tsv, generate_fixtures.py, raw/,
  the raw-synthetic symlink alias and README.md;
- stub-simulated curl/gzip/STAR/fasterq failures fail closed and leave no
  truncated outputs; the success paths still install validated outputs.
"""
import gzip
import hashlib
import os
import re
import runpy
import shutil
import subprocess
import sys
import tempfile

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def fail(msg):
    print("FAIL: " + msg, file=sys.stderr)
    sys.exit(1)


def check(cond, msg):
    if not cond:
        fail(msg)


def read_text(path):
    with open(path, "r", encoding="utf-8") as fh:
        return fh.read()


SHELL_MARKER = "  Shell (expanded):"
DEPENDENCIES_LINE_RE = re.compile(r"^  Dependencies:\s*\[")


def parse_debug_shells(path):
    """Extract {rule_name: expanded_shell} from `oxo-flow debug` output.

    A rule section is ``── Rule: <name> ──`` followed by metadata lines.
    The shell starts on the same line as ``Shell (expanded):`` (that first
    shell line must be kept) and runs to the end of the section, excluding
    an optional trailing ``Dependencies: [...]`` metadata line. This keeps
    blank lines and arbitrary shell text (for example shell lines starting
    with two spaces and ``Word:``) instead of truncating on heuristics.
    """
    text = read_text(path)
    shells = {}
    for section in re.split(r"(?m)^── Rule: ", text)[1:]:
        name = section.split(" ──", 1)[0].strip()
        lines = section.splitlines()
        shell_idx = None
        for i, line in enumerate(lines):
            if line.startswith(SHELL_MARKER):
                shell_idx = i
                break
        if shell_idx is None:
            continue
        first = lines[shell_idx][len(SHELL_MARKER) :]
        if first.startswith(" "):
            first = first[1:]
        body = [first] + lines[shell_idx + 1 :]
        # Drop an optional trailing Dependencies metadata line (and any
        # blank separator lines after it), keeping body internal blank lines.
        j = len(body) - 1
        while j >= 0 and body[j].strip() == "":
            j -= 1
        if j >= 0 and DEPENDENCIES_LINE_RE.match(body[j]):
            body = body[:j]
        shells[name] = "\n".join(body).rstrip("\n")
    return shells


def check_debug_shell_parser():
    """Parser self-test: first line, blank lines, two-space+letter+colon
    shell text, and metadata-looking shell text must all be captured."""
    sample = (
        "Debug: Debugging 2 rules\n"
        "── Rule: demo_one ──\n"
        "  Description: first {config.unquoted}\n"
        "  Outputs: [\"out\"]\n"
        "  Shell (expanded): line1 {config.foo}\n"
        "line2\n"
        "\n"
        "  Label: value inside shell\n"
        "  Outputs: text inside shell\n"
        "  Dependencies: not metadata without JSON array\n"
        "line4\n"
        "  Dependencies: [\"dep\"]\n"
        "\n"
        "── Rule: demo_two ──\n"
        "  Description: no shell\n"
        "  Outputs: [\"out2\"]\n"
        "  Dependencies: [\"demo_one\"]\n"
    )
    fd, path = tempfile.mkstemp(prefix="oxo-debug-parse-", suffix=".txt")
    try:
        with os.fdopen(fd, "w", encoding="utf-8") as fh:
            fh.write(sample)
        shells = parse_debug_shells(path)
    finally:
        try:
            os.unlink(path)
        except OSError:
            pass
    expected = (
        "line1 {config.foo}\nline2\n\n  Label: value inside shell\n"
        "  Outputs: text inside shell\n"
        "  Dependencies: not metadata without JSON array\nline4"
    )
    check(
        shells.get("demo_one") == expected,
        "debug shell parser lost first/blank/two-space-colon lines: {!r}".format(
            shells.get("demo_one")
        ),
    )
    check("demo_two" not in shells, "debug shell parser invented shell for rule without one")
    return shells


def parse_source_rules():
    """Extract {rule_name: {shell, block}} from main.oxoflow."""
    text = read_text(os.path.join(ROOT, "main.oxoflow"))
    rules = {}
    for block in re.split(r"(?m)^\[\[rules\]\]\s*$", text)[1:]:
        m = re.search(r'(?m)^name = "([^"]+)"', block)
        if not m:
            continue
        name = m.group(1)
        sm = re.search(r'(?ms)^shell = """\n(.*?)\n"""', block)
        rules[name] = {"shell": sm.group(1) if sm else "", "block": block}
    return rules, text


def check_expanded_shells(shells):
    tokens = [
        "{sample}",
        "{config.",
        "{meta.",
        "{threads}",
        "{effective_threads}",
        "{effective_memory_mb}",
        "{input[",
        "{input}",
        "{output[",
        "{output}",
        "{variable}",
        "{contrast}",
    ]
    check("get_genome" in shells, "debug output missing get_genome shell")
    check("get_annotation" in shells, "debug output missing get_annotation shell")
    check("star_index" in shells, "debug output missing star_index shell")
    check(
        any(k.startswith("star_align_units_") for k in shells),
        "debug output missing star_align shell",
    )
    check("multiqc" in shells, "debug output missing multiqc shell")
    for name, shell in shells.items():
        for tok in tokens:
            check(
                tok not in shell,
                "unexpanded placeholder {} in rendered shell of {}".format(tok, name),
            )
    check(
        ".oxo-flow/tmp" not in "".join(shells.values()),
        "rendered shells still use .oxo-flow/tmp scratch",
    )


def check_source_static():
    rules, text = parse_source_rules()
    strict = [
        "get_genome",
        "get_annotation",
        "star_index",
        "star_align",
        "star_align_raw",
        "star_align_se",
        "star_align_se_raw",
        "get_sra",
        "fastp_pe",
        "fastp_se",
        "multiqc",
    ]
    for name in strict:
        check(name in rules, "main.oxoflow missing rule " + name)
        check(
            "set -euo pipefail" in rules[name]["shell"],
            "{} shell lacks set -euo pipefail".format(name),
        )
    check(".oxo-flow/tmp" not in text, "main.oxoflow still references .oxo-flow/tmp")
    for name in ("get_genome", "get_annotation"):
        sh = rules[name]["shell"]
        check("gzip -t" in sh, "{} lacks gzip -t validation".format(name))
        check("mv -f" in sh, "{} lacks staged mv".format(name))
    star_names = [
        "star_align",
        "star_align_raw",
        "star_align_se",
        "star_align_se_raw",
    ]
    for name in star_names:
        sh = rules[name]["shell"]
        check(
            "mktemp -d \"work/star_align_" in sh,
            "{} lacks work/ mktemp scratch".format(name),
        )
        check("trap " in sh, "{} lacks scratch cleanup trap".format(name))
        check("mv -f" in sh, "{} lacks staged mv outputs".format(name))
        check("cat " not in sh, "{} still uses trailing cat masking".format(name))
        check("Uniquely mapped reads %" in sh, "{} lacks STAR log validation".format(name))
    sh = rules["star_index"]["shell"]
    check("mktemp -d work/star_index." in sh, "star_index lacks work/ mktemp scratch")
    check("trap " in sh, "star_index lacks scratch cleanup trap")
    check(
        "for f in genomeParameters.txt Genome SA SAindex chrNameLength.txt sjdbInfo.txt; do" in sh,
        "star_index does not validate all core generated index files",
    )
    sh = rules["get_sra"]["shell"]
    check("trap " in sh, "get_sra lacks temp cleanup trap")
    check("head -c 1" in sh, "get_sra lacks FASTQ header validation")
    check("mv -f" in sh, "get_sra lacks staged mv outputs")


def read_tsv(path):
    with open(path, "r", encoding="utf-8") as fh:
        lines = [ln.rstrip("\n") for ln in fh if ln.strip()]
    header = lines[0].split("\t")
    return [dict(zip(header, ln.split("\t"))) for ln in lines[1:]]


EXPECTED_FIXTURE_SHA256 = {
    "raw/A-lane1_R1.fastq.gz": "59594375519c792c70453d9839f7a8a0cc4011985ed7feecadb78381bd0c69ca",
    "raw/A-lane1_R2.fastq.gz": "2e58267e7ba3efd6564c1e69527bf8d07a1b68664609013cfa071748a4d97ec1",
    "raw/A-lane2_R1.fastq.gz": "dfc3f93ccee6c9a37efbe35616c4ad964037c8e10a5c08a7c1254c2d229f2b70",
    "raw/A-lane2_R2.fastq.gz": "4639e1a96f90dda1612f4d26e6c4d35f41b62df36bab02aa6c42e3b45ad324a1",
    "raw/B-lane1_R1.fastq.gz": "4e4db1efb114ff31a88bd0123bf113b162496984a26be41ada768b60210b95b0",
    "raw/B-lane1_R2.fastq.gz": "a8f83e6c642206a94d36b2dea47115cb48c506b83154ceda0a4078b41ae915bb",
    "raw/C-lane1_R1.fastq.gz": "eeac32284d98087f414589d2ea8805578e0f13fb70a8a6479350457ebbff3053",
    "raw/C-lane1_R2.fastq.gz": "8b1dc40145295bdcb6fbb24085587ee7757b687762219d631f406f3812c3cf5f",
    "raw/D-lane1_R1.fastq.gz": "ae86f71e1bc0d53441e251c13082be08892237f6a8fa09d8d5e442c227209ea4",
    "raw/D-lane1_R2.fastq.gz": "0e7d5b69d6aa8399979f9eb47049d010608ef0291660775a0b9f2c87159d5b8d",
    "raw/E-lane1_R1.fastq.gz": "a2deb3e6b50a10ebdbd291fb4d0bcccc0fc10a8076989ca548c7138d434823de",
    "raw/E-lane1_R2.fastq.gz": "c127fe0b3ea526a4277982b3f2aac0ecb5d75d8c6723cee04a3d7aef0accbf30",
    "raw/F-lane1_R1.fastq.gz": "987086b9a87fe9b59001d96bc6fff1dddc406bf603124b77e4e38fb34b020cb1",
    "raw/F-lane1_R2.fastq.gz": "8bed860c4fa14f9cda1ae5a022eab60fa27d776a1d47eb65b7a40e57ad9df9c4",
    "raw/G-lane1_R1.fastq.gz": "0f3770fdbf0b1ceb4a31f7f71b20ccef5aaec17b54af292b37a581c7f7b70a3c",
    "raw/G-lane1_R2.fastq.gz": "9a3561b6ca103ab512dd9ce51527b4a03e2ef124fcc03ce8441c5983b29b4a1e",
    "raw/H-lane1_R1.fastq.gz": "f22fb709f9c283a96d9194537a3e508370d558b4b4899b74f041d16ca66bc147",
    "raw/H-lane1_R2.fastq.gz": "6427bed98dfc79d746fc5e283242aac1d4246f037d534ae746dfc311f2005718",
    "reference/genome.fa": "f4dec631757fba7cdcd7e81f5990505a141a340157a2460b15d74f787fed8e29",
    "reference/genes.gtf": "c182a6222ba7954bd18994c767ca0cbfae5c45fbca9907b556a50b5270097e9c",
    "reference/gene_symbol_map.tsv": "39eccdf2ca37fe6b207b74a8171e407ec978d0a84a865e9ac9d65bf410a87b2a",
}


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        while True:
            chunk = fh.read(65536)
            if not chunk:
                break
            h.update(chunk)
    return h.hexdigest()


def check_fixture_checksums_and_regeneration():
    fixtures = os.path.join(ROOT, "test", "fixtures")
    for rel, want in sorted(EXPECTED_FIXTURE_SHA256.items()):
        path = os.path.join(fixtures, rel)
        check(os.path.isfile(path), "missing fixture " + rel)
        got = sha256_file(path)
        check(got == want, "fixture checksum mismatch for {}: {}".format(rel, got))

    gen_src = os.path.join(fixtures, "generate_fixtures.py")
    work = tempfile.mkdtemp(prefix="oxo-fixture-regen-")
    try:
        dest_fixtures = os.path.join(work, "fixtures")
        os.makedirs(dest_fixtures)
        gen_copy = os.path.join(dest_fixtures, "generate_fixtures.py")
        with open(gen_src, "rb") as src, open(gen_copy, "wb") as dst:
            dst.write(src.read())
        p = subprocess.run(
            [sys.executable, gen_copy],
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            universal_newlines=True,
        )
        check(p.returncode == 0, "fixture regeneration failed: " + p.stderr)
        for rel, want in sorted(EXPECTED_FIXTURE_SHA256.items()):
            got_path = os.path.join(dest_fixtures, rel)
            check(os.path.isfile(got_path), "regenerator did not write " + rel)
            got = sha256_file(got_path)
            check(
                got == want,
                "regenerated fixture differs from committed {}: {}".format(rel, got),
            )
    finally:
        shutil.rmtree(work, ignore_errors=True)


def check_fixtures():
    check_fixture_checksums_and_regeneration()
    units_rows = read_tsv(os.path.join(ROOT, "config", "units.tsv"))
    sample_rows = read_tsv(os.path.join(ROOT, "config", "samples.tsv"))
    units = {r["unit_key"]: r for r in units_rows}
    samples = {r["sample_name"] for r in sample_rows}
    check(len(units) == 9, "expected 9 units in config/units.tsv")
    check(
        {r["sample_name"] for r in units_rows} <= samples,
        "units.tsv sample_name values missing from samples.tsv",
    )

    gen_path = os.path.join(ROOT, "test", "fixtures", "generate_fixtures.py")
    mod = runpy.run_path(gen_path, run_name="generate_fixtures_check")
    protocol = mod["PROTOCOL"]
    gen_units = mod["UNITS"]
    check(len(mod["GENES"]) == 400, "generator should define 400 genes")
    check(mod["PAIRS_PER_UNIT"] == 4000, "generator PAIRS_PER_UNIT changed")
    check(mod["READ_LEN"] == 100, "generator READ_LEN changed")
    check(set(protocol) == set(units), "generator PROTOCOL units != units.tsv units")
    check(set(gen_units) == set(units), "generator UNITS != units.tsv units")
    for unit_key, row in units.items():
        check(
            protocol[unit_key] == row["strandedness"],
            "strandedness mismatch for {}: generator {} vs units.tsv {}".format(
                unit_key, protocol[unit_key], row["strandedness"]
            ),
        )

    raw = os.path.join(ROOT, "test", "fixtures", "raw")
    alias = os.path.join(ROOT, "test", "fixtures", "raw-synthetic")
    check(mod["RAW"] == os.path.realpath(raw) or mod["RAW"] == raw,
          "generator RAW should be test/fixtures/raw")
    check(os.path.islink(alias), "test/fixtures/raw-synthetic should be a symlink")
    check(
        os.path.realpath(alias) == os.path.realpath(raw),
        "raw-synthetic should resolve to raw",
    )

    for unit_key in sorted(units):
        for mate in ("R1", "R2"):
            path = os.path.join(raw, "{}_{}.fastq.gz".format(unit_key, mate))
            check(os.path.isfile(path), "missing fixture " + path)
            with open(path, "rb") as fh:
                head = fh.read(10)
            check(head[:3] == b"\x1f\x8b\x08", "{} is not gzip".format(path))
            check(
                head[4:8] == b"\x00\x00\x00\x00",
                "{} gzip mtime is not deterministic (expected 0)".format(path),
            )
            with gzip.open(path, "rb") as fh:
                data = fh.read()
            lines = data.split(b"\n")
            if lines and lines[-1] == b"":
                lines = lines[:-1]
            check(
                len(lines) == 4 * mod["PAIRS_PER_UNIT"],
                "{} has {} lines, expected {}".format(
                    path, len(lines), 4 * mod["PAIRS_PER_UNIT"]
                ),
            )
            check(
                lines[0].startswith(b"@" + unit_key.encode("ascii") + b"_"),
                "{} first read name does not match unit".format(path),
            )
            for i in range(0, len(lines), 4):
                check(lines[i].startswith(b"@"), "{} bad FASTQ header".format(path))
                check(lines[i + 2] == b"+", "{} bad FASTQ plus line".format(path))
                check(
                    len(lines[i + 1]) == mod["READ_LEN"],
                    "{} read {} has wrong length".format(path, i // 4),
                )
                check(
                    len(lines[i + 3]) == mod["READ_LEN"],
                    "{} quality {} has wrong length".format(path, i // 4),
                )

    readme = read_text(os.path.join(ROOT, "README.md"))
    check("random-sequence" not in readme, "README still calls fixtures random-sequence")
    check("will abort at" not in readme, "README still claims raw fixtures abort at QC")
    check("coherent" in readme, "README should describe the coherent fixture kit")
    check(
        "raw-synthetic" in readme and "symlink" in readme,
        "README should document the raw-synthetic symlink alias",
    )
    check(
        "~50% spliced" not in readme and "~17% spliced" in readme,
        "README should state the actual ~17% spliced-pair fraction",
    )
    gen_text = read_text(gen_path)
    check(
        "Half the reads are spliced" not in gen_text
        and "About 17% of read pairs are spliced" in gen_text,
        "generator docstring should state the actual ~17% spliced-pair fraction",
    )
    check(
        "STAR file column 3" in gen_text and "0-based" in gen_text,
        "generator strandedness comment should name the STAR file column accurately",
    )


STUB_CURL = """#!/bin/sh
out=""
prev=""
for a in "$@"; do
  if [ "$prev" = "-o" ]; then out="$a"; fi
  prev="$a"
done
if [ -n "${STUB_CURL_LOG:-}" ]; then echo "curl $*" >> "$STUB_CURL_LOG"; fi
if [ -z "$out" ]; then
  if [ "${STUB_CURL_PROBE_FAIL:-0}" = "1" ]; then exit 22; fi
  exit 0
fi
if [ "${STUB_CURL_FAIL:-0}" = "1" ]; then exit 22; fi
if [ "${STUB_CURL_416_ONCE:-0}" = "1" ] && [ ! -f "${STUB_CURL_MARKER:-/nonexistent}" ]; then
  echo "curl: (22) The requested URL returned error: 416" >&2
  touch "$STUB_CURL_MARKER"
  exit 22
fi
if [ "${STUB_CURL_416_SILENT_ONCE:-0}" = "1" ] && [ ! -f "${STUB_CURL_SILENT_MARKER:-/nonexistent}" ]; then
  touch "$STUB_CURL_SILENT_MARKER"
  exit 0
fi
cp "$STUB_CURL_PAYLOAD" "$out"
exit 0
"""

STUB_STAR = """#!/bin/sh
prefix=""
genome_dir=""
run_mode=""
sa_bases="14"
prev=""
for a in "$@"; do
  if [ "$prev" = "--outFileNamePrefix" ]; then prefix="$a"; fi
  if [ "$prev" = "--genomeDir" ]; then genome_dir="$a"; fi
  if [ "$prev" = "--runMode" ]; then run_mode="$a"; fi
  if [ "$prev" = "--genomeSAindexNbases" ]; then sa_bases="$a"; fi
  prev="$a"
done
if [ -n "${STUB_STAR_LOG:-}" ]; then echo "star $*" >> "$STUB_STAR_LOG"; fi
if [ "$run_mode" = "genomeGenerate" ]; then
  if [ -n "$genome_dir" ]; then
    mkdir -p "$genome_dir"
    printf 'partial-index\\n' > "$genome_dir/SA"
  fi
  if [ "${STUB_STAR_GENOME_FAIL:-0}" = "1" ]; then exit 1; fi
  if [ "${STUB_STAR_GENOME_NOSENTINEL:-0}" = "1" ]; then exit 0; fi
  printf 'genomeParameters version 2.7.11b\\ngenomeSAindexNbases\\t%s\\n' "$sa_bases" > "$genome_dir/genomeParameters.txt"
  if [ "${STUB_STAR_GENOME_PARTIAL:-0}" = "1" ]; then exit 0; fi
  printf 'indexed\\n' > "$genome_dir/SA"
  printf 'genome\\n' > "$genome_dir/Genome"
  printf 'saindex\\n' > "$genome_dir/SAindex"
  printf 'chrA\\t320000\\t0\\n' > "$genome_dir/chrNameLength.txt"
  printf 'sjdb\\n' > "$genome_dir/sjdbInfo.txt"
  exit 0
fi
if [ -n "$prefix" ]; then
  mkdir -p "$prefix"
  printf 'N_unmapped\\t0\\n' > "$prefix/ReadsPerGene.out.tab"
  printf 'star log\\n' > "$prefix/Log.out"
  printf 'Started job on | t\\nUniquely mapped reads %% | 50.00\\n' > "$prefix/Log.final.out"
  : > "$prefix/SJ.out.tab"
fi
if [ "${STUB_STAR_FAIL:-0}" = "1" ]; then
  printf 'partial-bam-bytes'
  exit 1
fi
cp "$STUB_BAM_PAYLOAD" "$prefix/Aligned.sortedByCoord.out.bam"
exit 0
"""

STUB_FASTERQ = """#!/bin/sh
temp=""
out=""
prev=""
for a in "$@"; do
  if [ "$prev" = "--temp" ]; then temp="$a"; fi
  if [ "$prev" = "--outdir" ]; then out="$a"; fi
  prev="$a"
done
if [ -n "${STUB_FASTERQ_TEMPFILE:-}" ]; then echo "$temp" > "$STUB_FASTERQ_TEMPFILE"; fi
if [ -n "${STUB_FASTERQ_LOG:-}" ]; then echo "fasterq $*" >> "$STUB_FASTERQ_LOG"; fi
if [ "${STUB_FASTERQ_FAIL:-0}" = "1" ]; then exit 1; fi
cp "$STUB_FQ1" "$out/SRR123_1.fastq"
cp "$STUB_FQ2" "$out/SRR123_2.fastq"
exit 0
"""

STUB_SLEEP = "#!/bin/sh\nexit 0\n"


def make_stubs():
    stubdir = tempfile.mkdtemp(prefix="oxo-stubs-")
    for name, body in (
        ("curl", STUB_CURL),
        ("STAR", STUB_STAR),
        ("fasterq-dump", STUB_FASTERQ),
        ("sleep", STUB_SLEEP),
    ):
        path = os.path.join(stubdir, name)
        with open(path, "w", encoding="utf-8") as fh:
            fh.write(body)
        os.chmod(path, 0o755)
    return stubdir


def run_shell(shell, cwd, stubdir, extra_env=None, extra_path=None):
    env = os.environ.copy()
    prefix = (extra_path + os.pathsep) if extra_path else ""
    env["PATH"] = prefix + stubdir + os.pathsep + env.get("PATH", "")
    if extra_env:
        env.update(extra_env)
    p = subprocess.run(
        ["bash", "-c", shell],
        cwd=cwd,
        env=env,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        universal_newlines=True,
    )
    return p.returncode, p.stdout, p.stderr


def write_gz(path, data):
    with gzip.open(path, "wb") as fh:
        fh.write(data)


def assert_no_match(directory, prefix, msg):
    if os.path.isdir(directory):
        for name in os.listdir(directory):
            if name.startswith(prefix):
                fail(msg + " (left " + name + ")")


def download_lines(path):
    return [
        ln for ln in read_text(path).splitlines() if " -o " in ln
    ]


def render_override_shell(src_rules, rule, replacements):
    shell = src_rules[rule]["shell"]
    for key, val in replacements.items():
        shell = shell.replace(key, val)
    check("{config." not in shell, "{} override placeholders left".format(rule))
    return shell


def check_download_fail_closed(shells, src_rules, stubdir):
    genome_shell = shells["get_genome"]
    ann_shell = shells["get_annotation"]
    genome_override = render_override_shell(
        src_rules,
        "get_genome",
        {
            "{config.genome_fasta}": "override.fa",
            "{config.ref_species}": "homo_sapiens",
            "{config.ref_release}": "114",
            "{config.ref_build}": "GRCh38",
        },
    )
    ann_override = render_override_shell(
        src_rules,
        "get_annotation",
        {
            "{config.annotation_gtf}": "override.gtf",
            "{config.ref_species}": "homo_sapiens",
            "{config.ref_release}": "114",
            "{config.ref_build}": "GRCh38",
        },
    )
    work = tempfile.mkdtemp(prefix="oxo-dl-")
    try:
        # 1. all curl attempts fail: nonzero, no output, no temp leftovers.
        d = os.path.join(work, "curl-fail")
        os.makedirs(d)
        rc, _, _ = run_shell(
            genome_shell,
            d,
            stubdir,
            {"STUB_CURL_FAIL": "1", "STUB_CURL_LOG": os.path.join(d, "curl.log")},
        )
        check(rc != 0, "get_genome succeeded although curl failed every attempt")
        check(
            not os.path.exists(os.path.join(d, "resources", "genome.fasta")),
            "get_genome left a declared output after curl failure",
        )
        assert_no_match(
            os.path.join(d, "resources"), "genome.fasta.tmp", "left genome temp file"
        )
        log = read_text(os.path.join(d, "logs", "get-genome.log"))
        check("download failed after 40 attempts" in log, "missing get_genome failure log")

        # 2. truncated/corrupt gzip payload: nonzero, no output or bad .part.
        d = os.path.join(work, "bad-gzip")
        os.makedirs(d)
        payload = os.path.join(d, "bad.fa.gz")
        with open(payload, "wb") as fh:
            fh.write(b"this is not a gzip stream")
        rc, _, _ = run_shell(
            genome_shell,
            d,
            stubdir,
            {"STUB_CURL_PAYLOAD": payload, "STUB_CURL_FAIL": "0"},
        )
        check(rc != 0, "get_genome accepted an invalid gzip archive")
        check(
            not os.path.exists(os.path.join(d, "resources", "genome.fasta")),
            "get_genome wrote output from invalid gzip",
        )
        assert_no_match(
            os.path.join(d, "resources"),
            "genome.fasta",
            "invalid gzip left genome output/part files",
        )

        # 3. valid gzip: installed atomically, no .part left.
        d = os.path.join(work, "good-gzip")
        os.makedirs(d)
        payload = os.path.join(d, "good.fa.gz")
        write_gz(payload, b">chrA\nACGTACGT\n")
        rc, _, err = run_shell(
            genome_shell,
            d,
            stubdir,
            {"STUB_CURL_PAYLOAD": payload, "STUB_CURL_FAIL": "0"},
        )
        check(rc == 0, "get_genome failed on valid gzip payload: " + err)
        out = os.path.join(d, "resources", "genome.fasta")
        check(os.path.exists(out), "get_genome did not install valid output")
        with open(out, "rb") as fh:
            check(fh.read() == b">chrA\nACGTACGT\n", "get_genome output mismatch")
        check(
            not os.path.exists(out + ".part"),
            "get_genome left .part after success",
        )

        default_genome_url = (
            "https://ftp.ensembl.org/pub/release-114/fasta/homo_sapiens/dna/"
            "Homo_sapiens.GRCh38.dna.primary_assembly.fa.gz"
        )

        # 4a. existing valid output is kept on rerun when its provenance
        # marker matches the current URL (no curl contact).
        d = os.path.join(work, "rerun-skip")
        os.makedirs(os.path.join(d, "resources"))
        os.makedirs(os.path.join(d, "logs"))
        with open(os.path.join(d, "resources", "genome.fasta"), "wb") as fh:
            fh.write(b">chrA\nACGT\n")
        with open(os.path.join(d, "logs", "get-genome.source"), "w") as fh:
            fh.write(default_genome_url + "\n")
        rc, _, err = run_shell(
            genome_shell,
            d,
            stubdir,
            {"STUB_CURL_FAIL": "1", "STUB_CURL_LOG": os.path.join(d, "curl.log")},
        )
        check(rc == 0, "get_genome rerun skipped valid output incorrectly: " + err)
        check(
            not os.path.exists(os.path.join(d, "curl.log")),
            "get_genome rerun contacted curl despite matching provenance",
        )

        # 4b. missing provenance marker is unknown source -> refetch, never
        # silently stamp the old file with the new URL.
        d = os.path.join(work, "rerun-no-marker")
        os.makedirs(os.path.join(d, "resources"))
        with open(os.path.join(d, "resources", "genome.fasta"), "wb") as fh:
            fh.write(b">chrA\nOLDHUMAN\n")
        curl_log = os.path.join(d, "curl.log")
        rc, _, _ = run_shell(
            genome_shell,
            d,
            stubdir,
            {"STUB_CURL_FAIL": "1", "STUB_CURL_LOG": curl_log},
        )
        check(rc != 0, "get_genome reused output without provenance marker")
        check(os.path.exists(curl_log), "get_genome did not contact curl for unmarked output")
        check(
            not os.path.exists(os.path.join(d, "resources", "genome.fasta")),
            "get_genome kept unmarked output after failed refetch",
        )

        # 5a. complete valid .part + matching marker is accepted without a
        # ranged curl request.
        d = os.path.join(work, "complete-part")
        os.makedirs(os.path.join(d, "resources"))
        os.makedirs(os.path.join(d, "logs"))
        write_gz(
            os.path.join(d, "resources", "genome.fasta.part"), b">chrA\nACGT\n"
        )
        with open(os.path.join(d, "logs", "get-genome.source"), "w") as fh:
            fh.write(default_genome_url + "\n")
        rc, _, err = run_shell(
            genome_shell,
            d,
            stubdir,
            {"STUB_CURL_FAIL": "1", "STUB_CURL_LOG": os.path.join(d, "curl.log")},
        )
        check(rc == 0, "get_genome rejected an already-complete part: " + err)
        out = os.path.join(d, "resources", "genome.fasta")
        with open(out, "rb") as fh:
            check(fh.read() == b">chrA\nACGT\n", "get_genome complete-part content mismatch")
        check(
            not os.path.exists(os.path.join(d, "curl.log")),
            "get_genome contacted curl despite matching complete part",
        )

        # 5b. complete .part without a provenance marker is stale/unknown and
        # must be discarded and refetched, not stamped with the current URL.
        d = os.path.join(work, "complete-part-no-marker")
        os.makedirs(os.path.join(d, "resources"))
        write_gz(
            os.path.join(d, "resources", "genome.fasta.part"), b">chrA\nOLDPART\n"
        )
        curl_log = os.path.join(d, "curl.log")
        rc, _, _ = run_shell(
            genome_shell,
            d,
            stubdir,
            {"STUB_CURL_FAIL": "1", "STUB_CURL_LOG": curl_log},
        )
        check(rc != 0, "get_genome reused complete .part without provenance marker")
        check(os.path.exists(curl_log), "get_genome did not refetch unmarked .part")
        check(
            not os.path.exists(os.path.join(d, "resources", "genome.fasta")),
            "get_genome installed unmarked .part after failed refetch",
        )

        # 6. HTTP 416 on resume discards the range and restarts from byte 0.
        d = os.path.join(work, "http-416")
        os.makedirs(d)
        payload = os.path.join(d, "good.fa.gz")
        write_gz(payload, b">chrA\nTTTT\n")
        curl_log = os.path.join(d, "curl.log")
        rc, _, err = run_shell(
            genome_shell,
            d,
            stubdir,
            {
                "STUB_CURL_PAYLOAD": payload,
                "STUB_CURL_FAIL": "0",
                "STUB_CURL_416_ONCE": "1",
                "STUB_CURL_MARKER": os.path.join(d, "seen416"),
                "STUB_CURL_LOG": curl_log,
            },
        )
        check(rc == 0, "get_genome did not recover from HTTP 416: " + err)
        with open(os.path.join(d, "resources", "genome.fasta"), "rb") as fh:
            check(fh.read() == b">chrA\nTTTT\n", "get_genome 416 recovery content mismatch")
        check(
            len(download_lines(curl_log)) == 2,
            "get_genome did not restart once after HTTP 416",
        )

        # 7. curl 8.x silent-416 behavior: rc 0 leaves stale .part invalid;
        # a preexisting bad .part must trigger a restart from byte 0.
        d = os.path.join(work, "http-416-silent")
        os.makedirs(os.path.join(d, "resources"))
        os.makedirs(os.path.join(d, "logs"))
        with open(os.path.join(d, "logs", "get-genome.source"), "w") as fh:
            fh.write(default_genome_url + "\n")
        with open(os.path.join(d, "resources", "genome.fasta.part"), "wb") as fh:
            fh.write(b"stale-partial-tail")
        payload = os.path.join(d, "good.fa.gz")
        write_gz(payload, b">chrA\nGGGG\n")
        curl_log = os.path.join(d, "curl.log")
        rc, _, err = run_shell(
            genome_shell,
            d,
            stubdir,
            {
                "STUB_CURL_PAYLOAD": payload,
                "STUB_CURL_FAIL": "0",
                "STUB_CURL_416_SILENT_ONCE": "1",
                "STUB_CURL_SILENT_MARKER": os.path.join(d, "seen-silent416"),
                "STUB_CURL_LOG": curl_log,
            },
        )
        check(rc == 0, "get_genome did not recover from curl-8 silent 416: " + err)
        with open(os.path.join(d, "resources", "genome.fasta"), "rb") as fh:
            check(fh.read() == b">chrA\nGGGG\n", "silent-416 recovery content mismatch")
        check(
            len(download_lines(curl_log)) == 2,
            "get_genome did not restart once after curl-8 silent 416",
        )

        # 8. valid gzip but structurally invalid FASTA payload is rejected.
        d = os.path.join(work, "non-fasta-gzip")
        os.makedirs(d)
        payload = os.path.join(d, "bad.fa.gz")
        write_gz(payload, b"not a fasta file\n")
        rc, _, _ = run_shell(
            genome_shell,
            d,
            stubdir,
            {"STUB_CURL_PAYLOAD": payload, "STUB_CURL_FAIL": "0"},
        )
        check(rc != 0, "get_genome accepted a gzip payload that is not FASTA")
        check(
            not os.path.exists(os.path.join(d, "resources", "genome.fasta")),
            "get_genome wrote output from non-FASTA gzip",
        )

        # 9. legacy truncated existing FASTA (no trailing newline) is
        # rejected and redownloaded, not skipped.
        d = os.path.join(work, "legacy-truncated-fasta")
        os.makedirs(os.path.join(d, "resources"))
        with open(os.path.join(d, "resources", "genome.fasta"), "wb") as fh:
            fh.write(b">chrA\nACGTAC")
        payload = os.path.join(d, "good.fa.gz")
        write_gz(payload, b">chrA\nNEWSEQUENCE\n")
        curl_log = os.path.join(d, "curl.log")
        rc, _, err = run_shell(
            genome_shell,
            d,
            stubdir,
            {
                "STUB_CURL_PAYLOAD": payload,
                "STUB_CURL_FAIL": "0",
                "STUB_CURL_LOG": curl_log,
            },
        )
        check(rc == 0, "get_genome did not redownload legacy truncated output: " + err)
        check(os.path.exists(curl_log), "get_genome skipped legacy truncated output")
        with open(os.path.join(d, "resources", "genome.fasta"), "rb") as fh:
            check(fh.read() == b">chrA\nNEWSEQUENCE\n", "legacy FASTA was not replaced")
        # Same truncated output with curl failing: must fail closed and drop it.
        d = os.path.join(work, "legacy-truncated-fasta-fail")
        os.makedirs(os.path.join(d, "resources"))
        with open(os.path.join(d, "resources", "genome.fasta"), "wb") as fh:
            fh.write(b">chrA\nACGTAC")
        rc, _, _ = run_shell(genome_shell, d, stubdir, {"STUB_CURL_FAIL": "1"})
        check(rc != 0, "get_genome accepted legacy truncated output on curl failure")
        check(
            not os.path.exists(os.path.join(d, "resources", "genome.fasta")),
            "get_genome kept legacy truncated output after failed redownload",
        )

        # 10. legacy fake/truncated existing GTF (comment-only whitespace
        # record) is rejected and redownloaded.
        d = os.path.join(work, "legacy-fake-gtf")
        os.makedirs(os.path.join(d, "resources"))
        with open(os.path.join(d, "resources", "genome.gtf"), "wb") as fh:
            fh.write(b"# one two three four five six seven eight nine\n")
        valid_gtf = b'chr1\tsynth\tgene\t1\t10\t.\t+\t.\tgene_id "g1";\n'
        payload = os.path.join(d, "good.gtf.gz")
        write_gz(payload, valid_gtf)
        curl_log = os.path.join(d, "curl.log")
        rc, _, err = run_shell(
            ann_shell,
            d,
            stubdir,
            {
                "STUB_CURL_PAYLOAD": payload,
                "STUB_CURL_FAIL": "0",
                "STUB_CURL_LOG": curl_log,
            },
        )
        check(rc == 0, "get_annotation did not redownload legacy fake GTF: " + err)
        check(os.path.exists(curl_log), "get_annotation skipped legacy fake GTF")
        with open(os.path.join(d, "resources", "genome.gtf"), "rb") as fh:
            check(fh.read() == valid_gtf, "legacy GTF was not replaced")
        # Same fake GTF with curl failing: fail closed and drop it.
        d = os.path.join(work, "legacy-fake-gtf-fail")
        os.makedirs(os.path.join(d, "resources"))
        with open(os.path.join(d, "resources", "genome.gtf"), "wb") as fh:
            fh.write(b"# one two three four five six seven eight nine\n")
        rc, _, _ = run_shell(ann_shell, d, stubdir, {"STUB_CURL_FAIL": "1"})
        check(rc != 0, "get_annotation accepted legacy fake GTF on curl failure")
        check(
            not os.path.exists(os.path.join(d, "resources", "genome.gtf")),
            "get_annotation kept legacy fake GTF after failed redownload",
        )

        # 10b. curl 8.x silent 416 on an annotation .part also restarts.
        d = os.path.join(work, "gtf-silent416")
        os.makedirs(os.path.join(d, "resources"))
        os.makedirs(os.path.join(d, "logs"))
        with open(os.path.join(d, "logs", "get-annotation.source"), "w") as fh:
            fh.write(
                "https://ftp.ensembl.org/pub/release-114/gtf/homo_sapiens/"
                "Homo_sapiens.GRCh38.114.gtf.gz\n"
            )
        with open(os.path.join(d, "resources", "genome.gtf.part"), "wb") as fh:
            fh.write(b"stale-gtf-part")
        payload = os.path.join(d, "good.gtf.gz")
        write_gz(payload, valid_gtf)
        curl_log = os.path.join(d, "curl.log")
        rc, _, err = run_shell(
            ann_shell,
            d,
            stubdir,
            {
                "STUB_CURL_PAYLOAD": payload,
                "STUB_CURL_FAIL": "0",
                "STUB_CURL_416_SILENT_ONCE": "1",
                "STUB_CURL_SILENT_MARKER": os.path.join(d, "seen-silent416"),
                "STUB_CURL_LOG": curl_log,
            },
        )
        check(rc == 0, "get_annotation did not recover from silent 416: " + err)
        with open(os.path.join(d, "resources", "genome.gtf"), "rb") as fh:
            check(fh.read() == valid_gtf, "annotation silent-416 content mismatch")
        check(
            len(download_lines(curl_log)) == 2,
            "get_annotation did not restart once after silent 416",
        )

        # 11. local override: invalid override must not destroy a good output;
        # valid override installs atomically.
        d = os.path.join(work, "override-fasta")
        os.makedirs(os.path.join(d, "resources"))
        good_out = os.path.join(d, "resources", "genome.fasta")
        with open(good_out, "wb") as fh:
            fh.write(b">chrA\nGOOD\n")
        with open(os.path.join(d, "override.fa"), "wb") as fh:
            fh.write(b">chrA\nnot valid sequence with spaces\n")
        rc, _, _ = run_shell(genome_override, d, stubdir)
        check(rc != 0, "get_genome accepted an invalid local FASTA override")
        with open(good_out, "rb") as fh:
            check(fh.read() == b">chrA\nGOOD\n", "bad override destroyed good genome output")
        assert_no_match(
            os.path.join(d, "resources"), "genome.fasta.tmp", "bad override left temp file"
        )
        with open(os.path.join(d, "override.fa"), "wb") as fh:
            fh.write(b">chrA\nNEWGOOD\n")
        rc, _, err = run_shell(genome_override, d, stubdir)
        check(rc == 0, "get_genome failed on valid local override: " + err)
        with open(good_out, "rb") as fh:
            check(fh.read() == b">chrA\nNEWGOOD\n", "valid local override not installed")

        d = os.path.join(work, "override-gtf")
        os.makedirs(os.path.join(d, "resources"))
        good_gtf = os.path.join(d, "resources", "genome.gtf")
        with open(good_gtf, "wb") as fh:
            fh.write(valid_gtf)
        with open(os.path.join(d, "override.gtf"), "wb") as fh:
            fh.write(b"chr1\tgene\t1\t10\t.\t+\t.\tgene_id g1\n")
        rc, _, _ = run_shell(ann_override, d, stubdir)
        check(rc != 0, "get_annotation accepted an invalid local GTF override")
        with open(good_gtf, "rb") as fh:
            check(fh.read() == valid_gtf, "bad override destroyed good GTF output")
        assert_no_match(
            os.path.join(d, "resources"), "genome.gtf.tmp", "bad GTF override left temp file"
        )

        # 11b. the committed synthetic reference passes the structural
        # validators used on local overrides (tiny end-to-end kit).
        ref_dir = os.path.join(ROOT, "test", "fixtures", "reference")
        d = os.path.join(work, "fixture-override-fasta")
        os.makedirs(d)
        ref_fa = os.path.join(ref_dir, "genome.fa")
        with open(ref_fa, "rb") as src, open(os.path.join(d, "override.fa"), "wb") as dst:
            dst.write(src.read())
        rc, _, err = run_shell(genome_override, d, stubdir)
        check(rc == 0, "valid_fasta rejected committed reference genome: " + err)
        d = os.path.join(work, "fixture-override-gtf")
        os.makedirs(d)
        ref_gtf = os.path.join(ref_dir, "genes.gtf")
        with open(ref_gtf, "rb") as src, open(os.path.join(d, "override.gtf"), "wb") as dst:
            dst.write(src.read())
        rc, _, err = run_shell(ann_override, d, stubdir)
        check(rc == 0, "valid_gtf rejected committed reference GTF: " + err)

        # 12. GTF sanity: valid gzip but not a GTF must be rejected.
        d = os.path.join(work, "bad-gtf")
        os.makedirs(d)
        payload = os.path.join(d, "bad.gtf.gz")
        write_gz(payload, b"not a gtf record\n")
        rc, _, _ = run_shell(
            ann_shell,
            d,
            stubdir,
            {"STUB_CURL_PAYLOAD": payload, "STUB_CURL_FAIL": "0"},
        )
        check(rc != 0, "get_annotation accepted a non-GTF payload")
        check(
            not os.path.exists(os.path.join(d, "resources", "genome.gtf")),
            "get_annotation wrote output from invalid GTF",
        )
        assert_no_match(
            os.path.join(d, "resources"),
            "genome.gtf",
            "invalid GTF left genome.gtf output/part files",
        )
    finally:
        shutil.rmtree(work, ignore_errors=True)


def check_star_fail_closed(shells, stubdir):
    names = sorted(k for k in shells if k.startswith("star_align_units_"))
    check(bool(names), "no expanded star_align rule found in debug output")
    name = names[0]
    shell = shells[name]
    sample = name.split("star_align_units_", 1)[1]
    bam_payload = tempfile.NamedTemporaryFile(prefix="oxo-bam-", suffix=".gz", delete=False)
    bam_payload.close()
    try:
        write_gz(bam_payload.name, b"fake-bam-payload\n")
        work = tempfile.mkdtemp(prefix="oxo-star-")
        try:
            # Failure: STAR writes partial logs/BAM into scratch then exits 1.
            d = os.path.join(work, "fail")
            outdir = os.path.join(d, "results", "star", sample)
            os.makedirs(outdir)
            stale = os.path.join(outdir, "Log.final.out")
            with open(stale, "w", encoding="utf-8") as fh:
                fh.write("stale\n")
            rc, _, _ = run_shell(
                shell,
                d,
                stubdir,
                {"STUB_STAR_FAIL": "1", "STUB_STAR_LOG": os.path.join(d, "star.log")},
            )
            check(rc != 0, "star_align succeeded although STAR exited 1")
            for fn in (
                "Aligned.sortedByCoord.out.bam",
                "ReadsPerGene.out.tab",
                "Log.out",
                "SJ.out.tab",
                "Log.final.out",
            ):
                check(
                    not os.path.exists(os.path.join(outdir, fn)),
                    "star_align left declared output {} after STAR failure".format(fn),
                )
            assert_no_match(
                os.path.join(d, "work"),
                "star_align_",
                "star_align left scratch dir after STAR failure",
            )
            check(
                not os.path.exists(os.path.join(d, ".oxo-flow")),
                "star_align touched .oxo-flow checkpoint scratch",
            )

            # Success: validated staged outputs are moved into results/.
            d = os.path.join(work, "ok")
            os.makedirs(d)
            rc, _, err = run_shell(
                shell,
                d,
                stubdir,
                {"STUB_STAR_FAIL": "0", "STUB_BAM_PAYLOAD": bam_payload.name},
            )
            check(rc == 0, "star_align failed on stub STAR success: " + err)
            outdir = os.path.join(d, "results", "star", sample)
            for fn in (
                "Aligned.sortedByCoord.out.bam",
                "ReadsPerGene.out.tab",
                "Log.out",
                "SJ.out.tab",
                "Log.final.out",
            ):
                check(
                    os.path.isfile(os.path.join(outdir, fn)),
                    "star_align missing output {} on success".format(fn),
                )
            with open(os.path.join(outdir, "Aligned.sortedByCoord.out.bam"), "rb") as fh:
                got = fh.read()
            with open(bam_payload.name, "rb") as fh:
                want = fh.read()
            check(got == want, "star_align BAM content mismatch")
            final_log = read_text(os.path.join(outdir, "Log.final.out"))
            check(
                "Uniquely mapped reads %" in final_log,
                "star_align did not move STAR Log.final.out",
            )
            assert_no_match(
                os.path.join(d, "work"),
                "star_align_",
                "star_align left scratch dir after success",
            )
        finally:
            shutil.rmtree(work, ignore_errors=True)
    finally:
        os.unlink(bam_payload.name)


def render_get_sra_shell(src_rules):
    shell = src_rules["get_sra"]["shell"]
    repl = {
        "{config.raw_dir}": "raw",
        "{threads}": "1",
        "{meta.sra}": "SRR123",
        "{sample}": "S-lane1",
        "{output[0]}": "raw/S-lane1_R1.fastq.gz",
        "{output[1]}": "raw/S-lane1_R2.fastq.gz",
    }
    for key, val in repl.items():
        shell = shell.replace(key, val)
    check("{meta." not in shell and "{config." not in shell, "get_sra placeholders left")
    return shell


def check_get_sra_fail_closed(src_rules, stubdir):
    shell = render_get_sra_shell(src_rules)
    work = tempfile.mkdtemp(prefix="oxo-sra-")
    try:
        # Failure: fasterq-dump exits 1; outputs and temp dir must be absent.
        d = os.path.join(work, "fail")
        os.makedirs(d)
        templog = os.path.join(d, "tempdir.txt")
        rc, _, _ = run_shell(
            shell,
            d,
            stubdir,
            {"STUB_FASTERQ_FAIL": "1", "STUB_FASTERQ_TEMPFILE": templog},
        )
        check(rc != 0, "get_sra succeeded although fasterq-dump failed")
        assert_no_match(os.path.join(d, "raw"), "S-lane1", "get_sra left reads after failure")
        check(os.path.exists(templog), "fasterq-dump stub was not invoked by get_sra")
        tmp_path = read_text(templog).strip()
        check(
            not os.path.exists(tmp_path),
            "get_sra left its mktemp dir behind after failure",
        )

        # Success: staged gzip outputs moved into place, temp dir cleaned.
        fq1 = os.path.join(work, "sr1.fastq")
        fq2 = os.path.join(work, "sr2.fastq")
        read1 = b"@SRR123.1 1/1\nACGTACGT\n+\nJJJJJJJJ\n"
        read2 = b"@SRR123.1 1/2\nTGCATGCA\n+\nJJJJJJJJ\n"
        with open(fq1, "wb") as fh:
            fh.write(read1)
        with open(fq2, "wb") as fh:
            fh.write(read2)
        d = os.path.join(work, "ok")
        os.makedirs(d)
        templog = os.path.join(d, "tempdir.txt")
        rc, _, err = run_shell(
            shell,
            d,
            stubdir,
            {
                "STUB_FASTERQ_FAIL": "0",
                "STUB_FQ1": fq1,
                "STUB_FQ2": fq2,
                "STUB_FASTERQ_TEMPFILE": templog,
            },
        )
        check(rc == 0, "get_sra failed on stub success: " + err)
        with gzip.open(os.path.join(d, "raw", "S-lane1_R1.fastq.gz"), "rb") as fh:
            check(fh.read() == read1, "get_sra R1 content mismatch")
        with gzip.open(os.path.join(d, "raw", "S-lane1_R2.fastq.gz"), "rb") as fh:
            check(fh.read() == read2, "get_sra R2 content mismatch")
        assert_no_match(os.path.join(d, "raw"), "S-lane1_R1.fastq.gz.tmp",
                        "get_sra left temp output after success")
        tmp_path = read_text(templog).strip()
        check(not os.path.exists(tmp_path), "get_sra left mktemp dir after success")
    finally:
        shutil.rmtree(work, ignore_errors=True)


def check_star_index(shells, stubdir):
    shell = shells["star_index"]
    work = tempfile.mkdtemp(prefix="oxo-idx-")
    try:
        def make_old(d):
            idx = os.path.join(d, "resources", "star_genome")
            os.makedirs(idx)
            with open(os.path.join(idx, "genomeParameters.txt"), "w", encoding="utf-8") as fh:
                fh.write("old sentinel\n")
            with open(os.path.join(idx, "SA"), "w", encoding="utf-8") as fh:
                fh.write("old index\n")

        def check_old_intact(d, label):
            idx = os.path.join(d, "resources", "star_genome")
            sentinel = read_text(os.path.join(idx, "genomeParameters.txt"))
            sa = read_text(os.path.join(idx, "SA"))
            check(sentinel == "old sentinel\n", label + ": sentinel changed")
            check(sa == "old index\n", label + ": old index files changed")

        def check_no_swap_leftovers(d, label):
            res = os.path.join(d, "resources")
            for name in os.listdir(res):
                check(not name.startswith("star_genome."), label + ": left " + name)
            assert_no_match(os.path.join(d, "work"), "star_index.", label + ": left scratch")

        # STAR genomeGenerate failure: old validated index is preserved and
        # partial staged files are cleaned.
        d = os.path.join(work, "fail")
        make_old(d)
        rc, _, _ = run_shell(
            shell, d, stubdir, {"STUB_STAR_GENOME_FAIL": "1"}
        )
        check(rc != 0, "star_index succeeded although STAR genomeGenerate failed")
        check_old_intact(d, "star_index failure")
        check_no_swap_leftovers(d, "star_index failure")

        # STAR exits 0 but writes no genomeParameters.txt sentinel: fail
        # closed and keep the old validated index.
        d = os.path.join(work, "no-sentinel")
        make_old(d)
        rc, _, _ = run_shell(
            shell, d, stubdir, {"STUB_STAR_GENOME_NOSENTINEL": "1"}
        )
        check(rc != 0, "star_index accepted a staged index with no sentinel")
        check_old_intact(d, "star_index missing sentinel")
        check_no_swap_leftovers(d, "star_index missing sentinel")

        # STAR exits 0 with genomeParameters.txt but missing core index
        # files (Genome/SAindex/chrNameLength.txt/sjdbInfo.txt): fail closed
        # and preserve the old validated index. This is the mutation case
        # for the pre-fix sentinel-only check.
        d = os.path.join(work, "partial")
        make_old(d)
        rc, _, _ = run_shell(
            shell, d, stubdir, {"STUB_STAR_GENOME_PARTIAL": "1"}
        )
        check(rc != 0, "star_index accepted a sentinel-only partial index")
        check_old_intact(d, "star_index partial index")
        check_no_swap_leftovers(d, "star_index partial index")

        old_shell = shell.replace(
            "for f in genomeParameters.txt Genome SA SAindex chrNameLength.txt sjdbInfo.txt; do\n"
            "    if [ ! -s \"$stage/$f\" ]; then\n"
            "        echo \"ERROR: STAR genomeGenerate produced no non-empty $f in the staged index\" >&2\n"
            "        exit 1\n"
            "    fi\n"
            "done",
            "if [ ! -s \"$stage/genomeParameters.txt\" ]; then\n"
            "    echo \"ERROR: STAR genomeGenerate produced no genomeParameters.txt sentinel\" >&2\n"
            "    exit 1\n"
            "fi",
            1,
        )
        check(old_shell != shell, "star_index old-logic mutation setup failed")
        d = os.path.join(work, "partial-old")
        make_old(d)
        rc, _, _ = run_shell(
            old_shell, d, stubdir, {"STUB_STAR_GENOME_PARTIAL": "1"}
        )
        check(
            rc == 0,
            "old sentinel-only star_index did not accept the partial stub; "
            "the partial-index fixture does not exercise the fixed guard",
        )

        # mktemp failure before anything runs: existing sentinel/index intact.
        d = os.path.join(work, "mktemp-fail")
        make_old(d)
        failbin = os.path.join(d, "failbin")
        os.makedirs(failbin)
        mpath = os.path.join(failbin, "mktemp")
        with open(mpath, "w", encoding="utf-8") as fh:
            fh.write("#!/bin/sh\nexit 1\n")
        os.chmod(mpath, 0o755)
        rc, _, _ = run_shell(shell, d, stubdir, extra_path=failbin)
        check(rc != 0, "star_index succeeded although mktemp failed")
        check_old_intact(d, "star_index mktemp failure")

        # Success: staged validated index replaces the old directory cleanly.
        d = os.path.join(work, "ok")
        make_old(d)
        rc, _, err = run_shell(
            shell, d, stubdir, {"STUB_STAR_GENOME_FAIL": "0"}
        )
        check(rc == 0, "star_index failed on stub STAR genomeGenerate success: " + err)
        idx = os.path.join(d, "resources", "star_genome")
        params = read_text(os.path.join(idx, "genomeParameters.txt"))
        check(
            "genomeParameters version 2.7.11b" in params,
            "star_index did not install staged genomeParameters.txt",
        )
        check(
            "genomeSAindexNbases\t14" in params,
            "star_index genomeParameters.txt changed unexpectedly",
        )
        for fname in (
            "genomeParameters.txt",
            "Genome",
            "SA",
            "SAindex",
            "chrNameLength.txt",
            "sjdbInfo.txt",
        ):
            path = os.path.join(idx, fname)
            check(
                os.path.isfile(path) and os.path.getsize(path) > 0,
                "star_index did not install non-empty " + fname,
            )
        check_no_swap_leftovers(d, "star_index success")
    finally:
        shutil.rmtree(work, ignore_errors=True)


def main(argv):
    if len(argv) != 2:
        fail("usage: offline_checks.py <debug-output-file>")
    check_debug_shell_parser()
    shells = parse_debug_shells(argv[1])
    check_expanded_shells(shells)
    check_source_static()
    check_fixtures()
    src_rules, _ = parse_source_rules()
    stubdir = make_stubs()
    try:
        check_download_fail_closed(shells, src_rules, stubdir)
        check_star_fail_closed(shells, stubdir)
        check_star_index(shells, stubdir)
        check_get_sra_fail_closed(src_rules, stubdir)
    finally:
        shutil.rmtree(stubdir, ignore_errors=True)
    print("offline checks PASS")


if __name__ == "__main__":
    main(sys.argv)
