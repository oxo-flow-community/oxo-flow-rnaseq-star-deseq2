#!/usr/bin/env python3
"""Tiny-fixture profile and STAR index checks.

The committed fixture genome is 320,000 bp. STAR's default
genomeSAindexNbases=14 warns that the genome is too short and writes a
~1.5 GB SAindex; profiles/tiny.toml makes the STAR-recommended
min(14, log2(320000)/2 - 1) = 8 explicit and points the workflow at the
local fixture reference, annotation and symbol map.

Checks:
- static profile values, fixture files, and the SA-index recommendation;
- dry-run through the real engine with --profile tiny (profile_mode
  override semantics), plus a mutation removing profile_mode showing the
  tiny overrides disappear under the default "fill" mode;
- when a real STAR binary is available (PATH or $STAR), execute the
  tiny-profile get_genome/get_annotation/star_index commands and assert
  the generated index files and `genomeSAindexNbases 8`. CI installs STAR
  (apt rna-star), so that block executes on CI.
"""
import json
import math
import os
import re
import shutil
import tempfile

from testlib import (
    ROOT,
    CheckFailure,
    check,
    cleanup,
    dry_run_json,
    fail,
    plan_by_name,
    read_text,
    run_oxo,
    run_python_checks,
    run_shell,
)

INDEX_FILES = (
    "genomeParameters.txt",
    "Genome",
    "SA",
    "SAindex",
    "chrNameLength.txt",
    "sjdbInfo.txt",
)


def parse_profile(path):
    section = None
    values = {}
    for raw in read_text(path).splitlines():
        line = raw.strip()
        if not line or line.startswith("#"):
            continue
        m = re.match(r"^\[([^]]+)\]$", line)
        if m:
            section = m.group(1)
            continue
        if section != "config" or "=" not in line:
            continue
        key, val = line.split("=", 1)
        key = key.strip()
        val = val.strip()
        check(key and val, "malformed profile line: " + line)
        if val.startswith('"'):
            val = json.loads(val)
        values[key] = val
    return values


def fasta_length(path):
    total = 0
    with open(path, "r", encoding="utf-8") as fh:
        for line in fh:
            if line.startswith(">"):
                continue
            total += len(line.strip())
    return total


def check_tiny_profile_static():
    profile_path = os.path.join(ROOT, "profiles", "tiny.toml")
    check(os.path.isfile(profile_path), "profiles/tiny.toml is missing")
    profile = parse_profile(profile_path)
    expected_keys = {
        "raw_dir",
        "genome_fasta",
        "annotation_gtf",
        "gene_symbol_map",
        "star_index_extra",
    }
    check(
        set(profile) == expected_keys,
        "profiles/tiny.toml config keys changed: {}".format(sorted(profile)),
    )
    check(
        profile["raw_dir"] == "test/fixtures/raw",
        "tiny profile raw_dir mismatch: " + profile["raw_dir"],
    )
    check(
        profile["genome_fasta"] == "test/fixtures/reference/genome.fa",
        "tiny profile genome_fasta mismatch: " + profile["genome_fasta"],
    )
    check(
        profile["annotation_gtf"] == "test/fixtures/reference/genes.gtf",
        "tiny profile annotation_gtf mismatch: " + profile["annotation_gtf"],
    )
    check(
        profile["gene_symbol_map"] == "test/fixtures/reference/gene_symbol_map.tsv",
        "tiny profile gene_symbol_map mismatch: " + profile["gene_symbol_map"],
    )
    raw_path = os.path.join(ROOT, profile["raw_dir"])
    check(os.path.isdir(raw_path), "tiny profile raw_dir is not a directory")
    for key in ("genome_fasta", "annotation_gtf", "gene_symbol_map"):
        path = os.path.join(ROOT, profile[key])
        check(os.path.isfile(path) and os.path.getsize(path) > 0,
              "tiny profile fixture missing/empty: " + profile[key])

    genome_path = os.path.join(ROOT, profile["genome_fasta"])
    length = fasta_length(genome_path)
    check(length == 320000, "tiny fixture genome length changed: {}".format(length))
    recommended = min(14, int(math.log2(length) / 2 - 1))
    match = re.fullmatch(
        r"--genomeSAindexNbases\s+(\d+)", profile["star_index_extra"].strip()
    )
    check(match is not None,
          "tiny profile star_index_extra must be --genomeSAindexNbases N, got {!r}".format(
              profile["star_index_extra"]))
    configured = int(match.group(1))
    check(
        configured == recommended == 8,
        "tiny STAR SA index bases {} != STAR-recommended {} for {} bp".format(
            configured, recommended, length
        ),
    )
    # Default workflow remains upstream-faithful for real genomes.
    text = read_text(os.path.join(ROOT, "main.oxoflow"))
    workflow = text[text.index("\n[workflow]\n"):text.index("\n[config]\n")]
    check(
        re.search(r'(?m)^profile_mode\s*=\s*"override"\s*$', workflow) is not None,
        "main.oxoflow [workflow] must set profile_mode = \"override\" for tiny overrides",
    )
    check(
        re.search(r'(?m)^star_index_extra\s*=\s*""\s*$', text) is not None,
        "main.oxoflow default star_index_extra must stay empty for real genomes",
    )
    readme = read_text(os.path.join(ROOT, "README.md"))
    check("profiles/tiny.toml" in readme, "README does not document profiles/tiny.toml")
    check("--genomeSAindexNbases 8" in readme,
          "README does not document the tiny-genome --genomeSAindexNbases 8 setting")


def assert_tiny_plan(dry):
    check(dry.get("profile") == "tiny", "dry-run did not load tiny profile: {!r}".format(
        dry.get("profile")))
    check(not dry.get("missing_inputs"),
          "tiny profile dry-run has missing inputs: {}".format(dry.get("missing_inputs")))
    plan = plan_by_name(dry["plan"])
    check("star_index" in plan, "tiny plan missing star_index")
    star_cmd = plan["star_index"].get("command") or ""
    check(
        "--genomeSAindexNbases 8" in star_cmd,
        "tiny profile star_index command lacks --genomeSAindexNbases 8",
    )
    check(
        plan["star_index"].get("inputs_expanded")
        == ["resources/genome.fasta", "resources/genome.gtf"],
        "tiny star_index inputs changed: {}".format(
            plan["star_index"].get("inputs_expanded")
        ),
    )
    gcmd = plan["get_genome"].get("command") or ""
    acmd = plan["get_annotation"].get("command") or ""
    check(
        'if [ -n "test/fixtures/reference/genome.fa" ]; then' in gcmd,
        "tiny profile get_genome did not take the local fixture override branch",
    )
    check(
        'if [ -n "test/fixtures/reference/genes.gtf" ]; then' in acmd,
        "tiny profile get_annotation did not take the local fixture override branch",
    )
    check("test/fixtures/reference/genome.fa" in gcmd,
          "tiny get_genome command lacks fixture fasta path")
    check("test/fixtures/reference/genes.gtf" in acmd,
          "tiny get_annotation command lacks fixture GTF path")
    check(
        plan["fastp_pe_units_A-lane1"].get("inputs_expanded")
        == [
            "test/fixtures/raw/A-lane1_R1.fastq.gz",
            "test/fixtures/raw/A-lane1_R2.fastq.gz",
        ],
        "tiny profile raw_dir did not resolve fixture reads: {}".format(
            plan["fastp_pe_units_A-lane1"].get("inputs_expanded")
        ),
    )


def check_tiny_profile_dry_run():
    dry = dry_run_json(profile="tiny", samples="first:1")
    assert_tiny_plan(dry)


def check_profile_override_mutation():
    """Removing profile_mode = override must make the tiny checks fail."""
    work = tempfile.mkdtemp(prefix="oxo-tiny-profile-mut-")
    try:
        shutil.copy(os.path.join(ROOT, "main.oxoflow"),
                    os.path.join(work, "main.oxoflow"))
        shutil.copytree(os.path.join(ROOT, "config"), os.path.join(work, "config"))
        shutil.copytree(os.path.join(ROOT, "profiles"), os.path.join(work, "profiles"))
        for d in ("scripts", "envs", "test"):
            os.symlink(os.path.join(ROOT, d), os.path.join(work, d))
        wf = os.path.join(work, "main.oxoflow")
        text = read_text(wf)
        mut = re.sub(r'(?m)^profile_mode\s*=\s*"override"\s*\n', "", text, count=1)
        check(mut != text, "profile_mode mutation setup failed")
        with open(wf, "w", encoding="utf-8") as fh:
            fh.write(mut)
        p = run_oxo(
            [
                "dry-run",
                os.path.join(work, "main.oxoflow"),
                "--json",
                "--profile",
                "tiny",
                "--samples",
                "first:1",
            ],
            cwd=work,
        )
        check(p.returncode == 0, "fill-mode mutation dry-run failed: " + p.stderr[-1000:])
        dry = json.loads(p.stdout)
        plan = plan_by_name(dry["plan"])
        star_cmd = plan["star_index"].get("command") or ""
        check(
            "--genomeSAindexNbases 8" not in star_cmd,
            "fill-mode mutation unexpectedly kept tiny star_index_extra",
        )
        try:
            assert_tiny_plan(dry)
        except CheckFailure:
            pass
        else:
            fail("fill-mode mutation was not caught by assert_tiny_plan")
    finally:
        cleanup(work)


def find_star():
    cand = os.environ.get("STAR") or shutil.which("STAR")
    if cand and os.path.isfile(cand) and os.access(cand, os.X_OK):
        return os.path.abspath(cand)
    return None


def check_real_tiny_star_pipeline():
    star = find_star()
    if not star:
        print("SKIP: real STAR tiny-profile index check "
              "(no STAR in PATH/$STAR; CI has no STAR)")
        return
    dry = dry_run_json(profile="tiny", samples="first:1")
    assert_tiny_plan(dry)
    plan = plan_by_name(dry["plan"])
    print("real STAR tiny-profile index check using " + star)
    work = tempfile.mkdtemp(prefix="oxo-tiny-star-")
    try:
        os.symlink(os.path.join(ROOT, "test"), os.path.join(work, "test"))
        bindir = os.path.join(work, "bin")
        os.makedirs(bindir)
        os.symlink(star, os.path.join(bindir, "STAR"))
        env = {"PATH": bindir + os.pathsep + os.environ.get("PATH", "")}

        for name in ("get_genome", "get_annotation", "star_index"):
            cmd = plan[name].get("command")
            check(cmd, "tiny plan rule {} has no expanded command".format(name))
            rc, out, err = run_shell(cmd, work, env)
            check(
                rc == 0,
                "real tiny-profile {} failed (rc={}): {}\n{}".format(
                    name, rc, err[-1500:], out[-1000:]
                ),
            )

        genome_out = os.path.join(work, "resources", "genome.fasta")
        gtf_out = os.path.join(work, "resources", "genome.gtf")
        fixture_fa = os.path.join(ROOT, "test", "fixtures", "reference", "genome.fa")
        fixture_gtf = os.path.join(ROOT, "test", "fixtures", "reference", "genes.gtf")
        check(
            os.path.getsize(genome_out) == os.path.getsize(fixture_fa),
            "tiny get_genome did not install the fixture FASTA",
        )
        check(
            os.path.getsize(gtf_out) == os.path.getsize(fixture_gtf),
            "tiny get_annotation did not install the fixture GTF",
        )

        idx = os.path.join(work, "resources", "star_genome")
        for fname in INDEX_FILES:
            path = os.path.join(idx, fname)
            check(
                os.path.isfile(path) and os.path.getsize(path) > 0,
                "real STAR tiny index missing/empty file: " + fname,
            )
        params = read_text(os.path.join(idx, "genomeParameters.txt"))
        check(
            re.search(r"(?m)^genomeSAindexNbases\t8\s*$", params) is not None,
            "real STAR tiny index did not record genomeSAindexNbases 8:\n" + params,
        )
        check(
            "versionGenome\t" in params,
            "real STAR tiny genomeParameters.txt lacks versionGenome",
        )
        saidx_size = os.path.getsize(os.path.join(idx, "SAindex"))
        check(
            0 < saidx_size < 10 * 1024 * 1024,
            "real STAR tiny SAindex is {} bytes (expected a small 8-base index, "
            "not the ~1.5 GB default-14 index)".format(saidx_size),
        )
        res_names = os.listdir(os.path.join(work, "resources"))
        check(
            not any(n.startswith("star_genome.") for n in res_names),
            "star_index left swap leftovers: {}".format(res_names),
        )
        work_dir = os.path.join(work, "work")
        if os.path.isdir(work_dir):
            check(
                not any(n.startswith("star_index.") for n in os.listdir(work_dir)),
                "star_index left scratch dir under work/",
            )
    finally:
        cleanup(work)


def main():
    run_python_checks(
        [
            ("tiny-fixture profile values + STAR SA recommendation", check_tiny_profile_static),
            ("tiny profile dry-run local refs + --genomeSAindexNbases 8", check_tiny_profile_dry_run),
            ("profile_mode override mutation (fill mode loses overrides)", check_profile_override_mutation),
            ("real STAR tiny index files (optional; SKIP without STAR)", check_real_tiny_star_pipeline),
        ]
    )


if __name__ == "__main__":
    main()
