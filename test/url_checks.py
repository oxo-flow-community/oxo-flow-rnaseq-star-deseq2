#!/usr/bin/env python3
"""Reference URL derivation, fail-fast validation and source provenance checks.

Executed with deterministic stub curl/gzip payloads (no network):
- default ref_species/ref_release/ref_build render byte-identical Ensembl
  release-114 GRCh38 genome (primary + toplevel) and annotation URLs over
  HTTPS (annotation no longer FTP);
- alternate species/release/build values change all three URL paths and
  capitalise the file-name species prefix;
- invalid ref values fail fast before any curl call (both download rules);
  local reference overrides still bypass ref validation;
- logs/get-genome.source and logs/get-annotation.source record the download
  URL and a changed source refetches instead of reusing a stale output/.part;
- a mutation hardcoding the URLs (or reverting annotation to ftp://) fails
  the rendered-shell checks (see wiring mutation self-tests as well).
"""
import gzip
import os
import sys
import tempfile

from testlib import (
    ROOT,
    CheckFailure,
    check,
    cleanup,
    fail,
    parse_source_rules,
    read_text,
    run_python_checks,
    run_shell,
    write_executable,
)

DEFAULT_PRIMARY = "https://ftp.ensembl.org/pub/release-114/fasta/homo_sapiens/dna/Homo_sapiens.GRCh38.dna.primary_assembly.fa.gz"
DEFAULT_TOPLEVEL = "https://ftp.ensembl.org/pub/release-114/fasta/homo_sapiens/dna/Homo_sapiens.GRCh38.dna.toplevel.fa.gz"
DEFAULT_ANNOTATION = "https://ftp.ensembl.org/pub/release-114/gtf/homo_sapiens/Homo_sapiens.GRCh38.114.gtf.gz"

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
cp "$STUB_CURL_PAYLOAD" "$out"
exit 0
"""
STUB_SLEEP = "#!/bin/sh\nexit 0\n"


def make_stubdir():
    d = tempfile.mkdtemp(prefix="oxo-url-stubs-")
    write_executable(os.path.join(d, "curl"), STUB_CURL)
    write_executable(os.path.join(d, "sleep"), STUB_SLEEP)
    return d


def render_ref_shell(src_rules, rule, ref_species, ref_release, ref_build, override=""):
    shell = src_rules[rule]["shell"]
    key = "{config.genome_fasta}" if rule == "get_genome" else "{config.annotation_gtf}"
    repl = {
        key: override,
        "{config.ref_species}": ref_species,
        "{config.ref_release}": ref_release,
        "{config.ref_build}": ref_build,
    }
    for k, v in repl.items():
        shell = shell.replace(k, v)
    check("{config." not in shell, "{} placeholders left in rendered shell".format(rule))
    check("ftp://" not in shell, "{} shell still contains ftp://".format(rule))
    return shell


def write_gz(path, data):
    with gzip.open(path, "wb") as fh:
        fh.write(data)


def valid_fasta_gz(work, name, content=b">chrA\nACGTACGT\n"):
    p = os.path.join(work, name)
    write_gz(p, content)
    return p


def valid_gtf_gz(work, name):
    p = os.path.join(work, name)
    write_gz(p, b'chr1\tsynth\tgene\t1\t10\t.\t+\t.\tgene_id "g1";\n')
    return p


def download_lines(path):
    if not os.path.exists(path):
        return []
    return [ln for ln in read_text(path).splitlines() if " -o " in ln]


def probe_lines(path):
    if not os.path.exists(path):
        return []
    return [ln for ln in read_text(path).splitlines() if " -o " not in ln]


def urls_in(lines):
    out = []
    for ln in lines:
        for tok in ln.split():
            if tok.startswith("https://") or tok.startswith("ftp://"):
                out.append(tok)
    return out


def check_default_urls(src_rules):
    stubdir = make_stubdir()
    work = tempfile.mkdtemp(prefix="oxo-url-default-")
    try:
        # genome primary URL (probe succeeds)
        d = os.path.join(work, "genome")
        os.makedirs(d)
        payload = valid_fasta_gz(work, "genome.fa.gz")
        sh = render_ref_shell(src_rules, "get_genome", "homo_sapiens", "114", "GRCh38")
        log = os.path.join(d, "curl.log")
        rc, _, err = run_shell(
            sh, d, {"STUB_CURL_PAYLOAD": payload, "STUB_CURL_LOG": log}, stubdir
        )
        check(rc == 0, "default get_genome failed: " + err)
        dl = download_lines(log)
        check(len(dl) == 1, "expected one download call, got {}".format(dl))
        check(
            DEFAULT_PRIMARY in read_text(log),
            "default genome primary URL changed: {}".format(read_text(log)),
        )
        check(
            not any("ftp://" in ln for ln in read_text(log).splitlines()),
            "default get_genome used ftp://",
        )
        src = read_text(os.path.join(d, "logs", "get-genome.source")).strip()
        check(src == DEFAULT_PRIMARY, "source marker mismatch: " + src)

        # toplevel fallback URL (probe fails)
        d = os.path.join(work, "genome-toplevel")
        os.makedirs(d)
        log = os.path.join(d, "curl.log")
        rc, _, err = run_shell(
            sh,
            d,
            {
                "STUB_CURL_PAYLOAD": payload,
                "STUB_CURL_LOG": log,
                "STUB_CURL_PROBE_FAIL": "1",
            },
            stubdir,
        )
        check(rc == 0, "toplevel fallback get_genome failed: " + err)
        dl = download_lines(log)
        check(len(dl) == 1 and DEFAULT_TOPLEVEL in dl[0], "toplevel URL not used: {}".format(dl))
        check(
            DEFAULT_TOPLEVEL
            in read_text(os.path.join(d, "logs", "get-genome.source")),
            "toplevel source marker missing",
        )
        check(
            DEFAULT_PRIMARY in "".join(probe_lines(log)),
            "primary URL was not probed before toplevel fallback",
        )

        # annotation default URL (HTTPS, not FTP)
        d = os.path.join(work, "annotation")
        os.makedirs(d)
        payload_gtf = valid_gtf_gz(work, "genes.gtf.gz")
        sh_a = render_ref_shell(src_rules, "get_annotation", "homo_sapiens", "114", "GRCh38")
        log = os.path.join(d, "curl.log")
        rc, _, err = run_shell(
            sh_a, d, {"STUB_CURL_PAYLOAD": payload_gtf, "STUB_CURL_LOG": log}, stubdir
        )
        check(rc == 0, "default get_annotation failed: " + err)
        dl = download_lines(log)
        check(len(dl) == 1 and DEFAULT_ANNOTATION in dl[0], "annotation URL changed: {}".format(dl))
        check("ftp://" not in read_text(log), "annotation download used ftp://")
        src = read_text(os.path.join(d, "logs", "get-annotation.source")).strip()
        check(src == DEFAULT_ANNOTATION, "annotation source marker mismatch: " + src)
    finally:
        cleanup(stubdir)
        cleanup(work)


def check_alternate_refs(src_rules):
    stubdir = make_stubdir()
    work = tempfile.mkdtemp(prefix="oxo-url-alt-")
    try:
        payload = valid_fasta_gz(work, "alt.fa.gz")
        # genome alternate: species danio_rerio, release 115, build GRCz11
        alt_primary = (
            "https://ftp.ensembl.org/pub/release-115/fasta/danio_rerio/dna/"
            "Danio_rerio.GRCz11.dna.primary_assembly.fa.gz"
        )
        alt_toplevel = alt_primary.replace("primary_assembly", "toplevel")
        sh = render_ref_shell(src_rules, "get_genome", "danio_rerio", "115", "GRCz11")
        d = os.path.join(work, "genome-primary")
        os.makedirs(d)
        log = os.path.join(d, "curl.log")
        rc, _, err = run_shell(
            sh, d, {"STUB_CURL_PAYLOAD": payload, "STUB_CURL_LOG": log}, stubdir
        )
        check(rc == 0, "alternate get_genome failed: " + err)
        check(alt_primary in read_text(log), "alternate genome URL not rendered: " + read_text(log))
        d = os.path.join(work, "genome-toplevel")
        os.makedirs(d)
        log = os.path.join(d, "curl.log")
        rc, _, err = run_shell(
            sh,
            d,
            {
                "STUB_CURL_PAYLOAD": payload,
                "STUB_CURL_LOG": log,
                "STUB_CURL_PROBE_FAIL": "1",
            },
            stubdir,
        )
        check(rc == 0, "alternate toplevel get_genome failed: " + err)
        check(alt_toplevel in read_text(log), "alternate toplevel URL not rendered: " + read_text(log))

        # annotation alternate: mus_musculus / 114 / GRCm39
        payload_gtf = valid_gtf_gz(work, "alt.gtf.gz")
        alt_gtf = (
            "https://ftp.ensembl.org/pub/release-114/gtf/mus_musculus/"
            "Mus_musculus.GRCm39.114.gtf.gz"
        )
        sh_a = render_ref_shell(src_rules, "get_annotation", "mus_musculus", "114", "GRCm39")
        d = os.path.join(work, "annotation")
        os.makedirs(d)
        log = os.path.join(d, "curl.log")
        rc, _, err = run_shell(
            sh_a, d, {"STUB_CURL_PAYLOAD": payload_gtf, "STUB_CURL_LOG": log}, stubdir
        )
        check(rc == 0, "alternate get_annotation failed: " + err)
        check(alt_gtf in read_text(log), "alternate annotation URL not rendered: " + read_text(log))
    finally:
        cleanup(stubdir)
        cleanup(work)


def check_invalid_refs_fail_fast(src_rules):
    stubdir = make_stubdir()
    work = tempfile.mkdtemp(prefix="oxo-url-invalid-")
    try:
        payload = valid_fasta_gz(work, "g.fa.gz")
        payload_gtf = valid_gtf_gz(work, "g.gtf.gz")
        cases = [
            ("get_genome", "Homo_sapiens", "114", "GRCh38", "invalid ref_species"),
            ("get_genome", "../evil", "114", "GRCh38", "invalid ref_species"),
            ("get_genome", "homo_sapiens", "release-114", "GRCh38", "invalid ref_release"),
            ("get_genome", "homo_sapiens", "", "GRCh38", "invalid ref_release"),
            ("get_genome", "homo_sapiens", "114", "GRCh/38", "invalid ref_build"),
            ("get_genome", "homo_sapiens", "114", "", "invalid ref_build"),
            ("get_annotation", "Homo_sapiens", "114", "GRCh38", "invalid ref_species"),
            ("get_annotation", "homo_sapiens", "114a", "GRCh38", "invalid ref_release"),
            ("get_annotation", "homo_sapiens", "114", "../GRCh38", "invalid ref_build"),
        ]
        for i, (rule, sp, rel, build, msg) in enumerate(cases):
            sh = render_ref_shell(src_rules, rule, sp, rel, build)
            d = os.path.join(work, "case%d" % i)
            os.makedirs(d)
            log = os.path.join(d, "curl.log")
            env = {
                "STUB_CURL_PAYLOAD": payload if rule == "get_genome" else payload_gtf,
                "STUB_CURL_LOG": log,
            }
            rc, _, _ = run_shell(sh, d, env, stubdir)
            check(rc != 0, "{} accepted invalid ref values {} {} {}".format(rule, sp, rel, build))
            check(not os.path.exists(log), "{} called curl despite invalid ref values".format(rule))
            logfile = os.path.join(
                d, "logs", "get-genome.log" if rule == "get_genome" else "get_annotation.log"
            )
            check(os.path.exists(logfile), "missing failure log for " + rule)
            check(
                msg in read_text(logfile),
                "expected '{}' in {} log: {}".format(msg, rule, read_text(logfile)[-300:]),
            )
            out = os.path.join(
                d, "resources", "genome.fasta" if rule == "get_genome" else "genome.gtf"
            )
            check(not os.path.exists(out), "{} wrote output despite invalid ref values".format(rule))

        # Local override bypasses ref validation entirely.
        override = os.path.join(work, "local.fa")
        with open(override, "wb") as fh:
            fh.write(b">chrA\nACGT\n")
        sh = render_ref_shell(
            src_rules, "get_genome", "../bad", "bad", "bad", override=override
        )
        d = os.path.join(work, "local-override")
        os.makedirs(d)
        log = os.path.join(d, "curl.log")
        rc, _, err = run_shell(sh, d, {"STUB_CURL_LOG": log}, stubdir)
        check(rc == 0, "local genome override failed with invalid ref values: " + err)
        check(not os.path.exists(log), "local override contacted curl")
        check(
            read_text(os.path.join(d, "resources", "genome.fasta")) == ">chrA\nACGT\n",
            "local override content mismatch",
        )
        check(
            read_text(os.path.join(d, "logs", "get-genome.source")).strip()
            == "local:" + override,
            "local override source marker mismatch",
        )
    finally:
        cleanup(stubdir)
        cleanup(work)


def check_source_provenance(src_rules):
    stubdir = make_stubdir()
    work = tempfile.mkdtemp(prefix="oxo-url-source-")
    try:
        sh_g = render_ref_shell(src_rules, "get_genome", "homo_sapiens", "114", "GRCh38")
        sh_a = render_ref_shell(src_rules, "get_annotation", "homo_sapiens", "114", "GRCh38")

        # Existing valid output + matching source marker: skip without curl.
        d = os.path.join(work, "genome-match")
        os.makedirs(os.path.join(d, "resources"))
        os.makedirs(os.path.join(d, "logs"))
        with open(os.path.join(d, "resources", "genome.fasta"), "wb") as fh:
            fh.write(b">chrA\nKEEPME\n")
        with open(os.path.join(d, "logs", "get-genome.source"), "w") as fh:
            fh.write(DEFAULT_PRIMARY + "\n")
        log = os.path.join(d, "curl.log")
        rc, _, err = run_shell(sh_g, d, {"STUB_CURL_LOG": log}, stubdir)
        check(rc == 0, "matching-source skip failed: " + err)
        check(not os.path.exists(log), "matching source unexpectedly contacted curl")
        check(
            read_text(os.path.join(d, "resources", "genome.fasta")) == ">chrA\nKEEPME\n",
            "matching source output changed",
        )

        # Existing valid output + old source marker: refetch new URL/content.
        d = os.path.join(work, "genome-changed")
        os.makedirs(os.path.join(d, "resources"))
        os.makedirs(os.path.join(d, "logs"))
        with open(os.path.join(d, "resources", "genome.fasta"), "wb") as fh:
            fh.write(b">chrA\nOLD\n")
        old_url = (
            "https://ftp.ensembl.org/pub/release-114/fasta/mus_musculus/dna/"
            "Mus_musculus.GRCm39.dna.primary_assembly.fa.gz"
        )
        with open(os.path.join(d, "logs", "get-genome.source"), "w") as fh:
            fh.write(old_url + "\n")
        payload = valid_fasta_gz(work, "new.fa.gz", b">chrA\nNEW\n")
        log = os.path.join(d, "curl.log")
        rc, _, err = run_shell(
            sh_g, d, {"STUB_CURL_PAYLOAD": payload, "STUB_CURL_LOG": log}, stubdir
        )
        check(rc == 0, "changed-source refetch failed: " + err)
        check(DEFAULT_PRIMARY in read_text(log), "changed source did not fetch new URL")
        check(
            read_text(os.path.join(d, "resources", "genome.fasta")) == ">chrA\nNEW\n",
            "changed source did not replace output",
        )
        check(
            read_text(os.path.join(d, "logs", "get-genome.source")).strip() == DEFAULT_PRIMARY,
            "changed source marker not updated",
        )

        # Stale .part with old source marker is discarded before refetch.
        d = os.path.join(work, "genome-part-changed")
        os.makedirs(os.path.join(d, "resources"))
        os.makedirs(os.path.join(d, "logs"))
        with open(os.path.join(d, "logs", "get-genome.source"), "w") as fh:
            fh.write(old_url + "\n")
        part = os.path.join(d, "resources", "genome.fasta.part")
        write_gz(part, b">chrA\nOLDPART\n")
        log = os.path.join(d, "curl.log")
        rc, _, err = run_shell(
            sh_g, d, {"STUB_CURL_PAYLOAD": payload, "STUB_CURL_LOG": log}, stubdir
        )
        check(rc == 0, "changed-source .part refetch failed: " + err)
        check(len(download_lines(log)) == 1, "changed source reused stale .part")
        check(
            read_text(os.path.join(d, "resources", "genome.fasta")) == ">chrA\nNEW\n",
            "changed source .part output mismatch",
        )

        # Annotation source changed: refetch over HTTPS.
        d = os.path.join(work, "annotation-changed")
        os.makedirs(os.path.join(d, "resources"))
        os.makedirs(os.path.join(d, "logs"))
        with open(os.path.join(d, "resources", "genome.gtf"), "wb") as fh:
            fh.write(b'chr1\tsynth\tgene\t1\t10\t.\t+\t.\tgene_id "old";\n')
        with open(os.path.join(d, "logs", "get-annotation.source"), "w") as fh:
            fh.write("ftp://ftp.ensembl.org/pub/release-114/gtf/homo_sapiens/Homo_sapiens.GRCh38.114.gtf.gz\n")
        payload_gtf = valid_gtf_gz(work, "new.gtf.gz")
        log = os.path.join(d, "curl.log")
        rc, _, err = run_shell(
            sh_a, d, {"STUB_CURL_PAYLOAD": payload_gtf, "STUB_CURL_LOG": log}, stubdir
        )
        check(rc == 0, "annotation changed-source refetch failed: " + err)
        check(DEFAULT_ANNOTATION in read_text(log), "annotation refetch URL mismatch")
        check("ftp://" not in read_text(log), "annotation refetch used ftp://")
        check(
            DEFAULT_ANNOTATION
            in read_text(os.path.join(d, "logs", "get-annotation.source")),
            "annotation marker not updated",
        )

        # Local override marker blocks a later download from skipping a stale
        # local copy: switching back to download must refetch.
        d = os.path.join(work, "local-then-download")
        os.makedirs(d)
        override = os.path.join(work, "override.fa")
        with open(override, "wb") as fh:
            fh.write(b">chrA\nLOCAL\n")
        sh_local = render_ref_shell(
            src_rules, "get_genome", "homo_sapiens", "114", "GRCh38", override=override
        )
        rc, _, err = run_shell(sh_local, d, {}, stubdir)
        check(rc == 0, "local override step failed: " + err)
        payload2 = valid_fasta_gz(work, "remote.fa.gz", b">chrA\nREMOTE\n")
        log = os.path.join(d, "curl.log")
        rc, _, err = run_shell(
            sh_g, d, {"STUB_CURL_PAYLOAD": payload2, "STUB_CURL_LOG": log}, stubdir
        )
        check(rc == 0, "download after local override failed: " + err)
        check(DEFAULT_PRIMARY in read_text(log), "download after local override skipped refetch")
        check(
            read_text(os.path.join(d, "resources", "genome.fasta")) == ">chrA\nREMOTE\n",
            "download after local override did not replace content",
        )
    finally:
        cleanup(stubdir)
        cleanup(work)


def check_no_ftp_in_workflow():
    text = read_text(os.path.join(ROOT, "main.oxoflow"))
    check("ftp://" not in text, "main.oxoflow still contains an ftp:// URL")
    check("https://ftp.ensembl.org/pub/release-" in text, "derived Ensembl HTTPS base missing")


def main():
    src_rules, _ = parse_source_rules()
    run_python_checks(
        [
            ("reference default URLs (genome primary/toplevel + HTTPS annotation)", lambda: check_default_urls(src_rules)),
            ("reference alternate species/release/build URLs", lambda: check_alternate_refs(src_rules)),
            ("invalid ref values fail fast; local override bypasses", lambda: check_invalid_refs_fail_fast(src_rules)),
            ("reference source provenance markers", lambda: check_source_provenance(src_rules)),
            ("no ftp:// URL remains", check_no_ftp_in_workflow),
        ]
    )


if __name__ == "__main__":
    main()
