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


def parse_debug_shells(path):
    """Extract {rule_name: expanded_shell} from `oxo-flow debug` output."""
    text = read_text(path)
    shells = {}
    for section in re.split(r"(?m)^── Rule: ", text)[1:]:
        name = section.split(" ──", 1)[0].strip()
        lines = section.splitlines()
        shell_lines = []
        in_shell = False
        for line in lines:
            if line.startswith("  Shell (expanded): "):
                in_shell = True
                shell_lines.append(line[len("  Shell (expanded): ") :])
                continue
            if in_shell:
                if line == "" or line.startswith("  Dependencies:"):
                    break
                shell_lines.append(line)
        if in_shell:
            shells[name] = "\n".join(shell_lines).rstrip("\n")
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
        "{output[",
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
            "mktemp -d work/star_align_" in sh,
            "{} lacks work/ mktemp scratch".format(name),
        )
        check("trap " in sh, "{} lacks scratch cleanup trap".format(name))
        check("mv -f" in sh, "{} lacks staged mv outputs".format(name))
        check("cat " not in sh, "{} still uses trailing cat masking".format(name))
        check("Uniquely mapped reads %" in sh, "{} lacks STAR log validation".format(name))
    sh = rules["star_index"]["shell"]
    check("mktemp -d work/star_index." in sh, "star_index lacks work/ mktemp scratch")
    check("trap " in sh, "star_index lacks scratch cleanup trap")
    sh = rules["get_sra"]["shell"]
    check("trap " in sh, "get_sra lacks temp cleanup trap")
    check("head -c 1" in sh, "get_sra lacks FASTQ header validation")
    check("mv -f" in sh, "get_sra lacks staged mv outputs")


def read_tsv(path):
    with open(path, "r", encoding="utf-8") as fh:
        lines = [ln.rstrip("\n") for ln in fh if ln.strip()]
    header = lines[0].split("\t")
    return [dict(zip(header, ln.split("\t"))) for ln in lines[1:]]


def check_fixtures():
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


STUB_CURL = """#!/bin/sh
out=""
prev=""
for a in "$@"; do
  if [ "$prev" = "-o" ]; then out="$a"; fi
  prev="$a"
done
if [ -z "$out" ]; then exit 0; fi
if [ -n "${STUB_CURL_LOG:-}" ]; then echo "curl $*" >> "$STUB_CURL_LOG"; fi
if [ "${STUB_CURL_FAIL:-0}" = "1" ]; then exit 22; fi
if [ "${STUB_CURL_416_ONCE:-0}" = "1" ] && [ ! -f "${STUB_CURL_MARKER:-/nonexistent}" ]; then
  echo "curl: (22) The requested URL returned error: 416" >&2
  touch "$STUB_CURL_MARKER"
  exit 22
fi
cp "$STUB_CURL_PAYLOAD" "$out"
exit 0
"""

STUB_STAR = """#!/bin/sh
prefix=""
prev=""
for a in "$@"; do
  if [ "$prev" = "--outFileNamePrefix" ]; then prefix="$a"; fi
  prev="$a"
done
if [ -n "${STUB_STAR_LOG:-}" ]; then echo "star $*" >> "$STUB_STAR_LOG"; fi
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


def run_shell(shell, cwd, stubdir, extra_env=None):
    env = os.environ.copy()
    env["PATH"] = stubdir + os.pathsep + env.get("PATH", "")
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


def check_download_fail_closed(shells, stubdir):
    genome_shell = shells["get_genome"]
    ann_shell = shells["get_annotation"]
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

        # 4. existing valid output is kept on rerun without contacting curl.
        d = os.path.join(work, "rerun-skip")
        os.makedirs(os.path.join(d, "resources"))
        with open(os.path.join(d, "resources", "genome.fasta"), "wb") as fh:
            fh.write(b">chrA\nACGT\n")
        rc, _, err = run_shell(
            genome_shell,
            d,
            stubdir,
            {"STUB_CURL_FAIL": "1", "STUB_CURL_LOG": os.path.join(d, "curl.log")},
        )
        check(rc == 0, "get_genome rerun skipped valid output incorrectly: " + err)
        check(
            not os.path.exists(os.path.join(d, "curl.log")),
            "get_genome rerun contacted curl despite valid output",
        )

        # 5. complete valid .part is accepted without a ranged curl request.
        d = os.path.join(work, "complete-part")
        os.makedirs(os.path.join(d, "resources"))
        write_gz(
            os.path.join(d, "resources", "genome.fasta.part"), b">chrA\nACGT\n"
        )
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
            "get_genome contacted curl despite a complete valid part",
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
            len(read_text(curl_log).splitlines()) == 2,
            "get_genome did not restart once after HTTP 416",
        )

        # 7. GTF sanity: valid gzip but not a GTF must be rejected.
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


def main(argv):
    if len(argv) != 2:
        fail("usage: offline_checks.py <debug-output-file>")
    shells = parse_debug_shells(argv[1])
    check_expanded_shells(shells)
    check_source_static()
    check_fixtures()
    src_rules, _ = parse_source_rules()
    stubdir = make_stubs()
    try:
        check_download_fail_closed(shells, stubdir)
        check_star_fail_closed(shells, stubdir)
        check_get_sra_fail_closed(src_rules, stubdir)
    finally:
        shutil.rmtree(stubdir, ignore_errors=True)
    print("offline checks PASS")


if __name__ == "__main__":
    main(sys.argv)
