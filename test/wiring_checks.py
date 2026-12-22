#!/usr/bin/env python3
"""Config-wiring, gate-matrix, env-pin and mutation checks.

All checks run offline with the pinned oxo-flow engine (dry-run/validate/
info only; no `oxo-flow run`):
- every `[config]` key is wired into the workflow (no ignored knobs), with
  explicit assertions for samples_file, diffexp_model, pca_variables and
  the ref_* URL derivation;
- dry-run gate matrix exercises all four alignment/trimming wiring
  branches, bwa/faidx toggles, pca_activate/pca_variables, multi-contrast
  scatter and metadata-driven get_sra / fastp per-unit values;
- env specs are all exact-pinned, referenced, and free of container
  backends; metadata/README claims match reality;
- mutation self-tests revert each fix (samples_file hardcode, literal empty
  model, fixed pca values, hardcoded URLs, ftp annotation URL, missing
  strict mode, missing stale cleanup, unpinned env) and assert the checks
  fail.
"""
import json
import os
import re
import shutil
import sys
import tempfile

from testlib import (
    CheckFailure,
    check,
    cleanup,
    dry_run_json,
    fail,
    parse_env_yaml,
    parse_source_rules,
    plan_by_name,
    read_text,
    ROOT,
    run_oxo,
    run_python_checks,
)

ALLOWED_CHANNELS = {"conda-forge", "bioconda", "nodefaults"}
PIN_RE = re.compile(r"^[A-Za-z0-9_.-]+\s*=\s*[0-9][A-Za-z0-9._+-]*$")
CONFIG_LINE_RE = re.compile(r"^([a-z][a-z0-9_]*)\s*=", re.M)


def parse_config(text):
    start = re.search(r"(?m)^\[config\]\s*$", text).start()
    end = re.search(r"(?m)^\[defaults\]\s*$", text[start:]).start() + start
    section = text[start:end]
    cfg = {}
    for line in section.splitlines():
        line = line.strip()
        if not line or line.startswith("#") or line.startswith("["):
            continue
        m = re.match(r'^([a-z][a-z0-9_]*)\s*=\s*"?(.*?)"?\s*$', line)
        if m:
            cfg[m.group(1)] = m.group(2)
    return cfg


def workflow_body(text):
    return text[text.index("[defaults]"):]


def strip_comment_lines(text):
    return "\n".join(ln for ln in text.splitlines() if not ln.lstrip().startswith("#"))


def assert_config_keys_all_used(text):
    cfg = parse_config(text)
    body = strip_comment_lines(workflow_body(text))
    unused = []
    for key in cfg:
        if not re.search(r"(\{config\." + re.escape(key) + r"\}|config\." + re.escape(key) + r"\b)", body):
            unused.append(key)
    check(not unused, "unused [config] keys (ignored knobs): " + ", ".join(sorted(unused)))
    # no removed/misleading knobs
    check("pca_labels" not in cfg, "unused pca_labels knob still declared")
    check("genome_url" not in cfg, "hardcoded genome_url knob should be derived from ref_*")
    check("annotation_url" not in cfg, "hardcoded annotation_url knob should be derived from ref_*")
    check("genome_url_toplevel" not in cfg, "hardcoded toplevel URL knob still declared")


def assert_deseq2_init_wiring(text):
    rules, _ = parse_source_rules(text)
    check("deseq2_init" in rules, "deseq2_init rule missing")
    block = rules["deseq2_init"]["block"]
    check(
        re.search(r'(?m)^input\s*=\s*\["results/counts/all\.tsv",\s*"\{config\.samples_file\}"\]', block),
        "deseq2_init input must declare results/counts/all.tsv and {config.samples_file}",
    )
    check(
        "config/samples.tsv" not in block,
        "deseq2_init still hardcodes config/samples.tsv",
    )
    check(
        '\\"{config.diffexp_model}\\"' in block,
        "deseq2_init script must pass quoted {config.diffexp_model}",
    )
    check(
        '\\"\\" {config.diffexp_variables}' not in block
        and '\\"\\" {config.diffexp_' not in block,
        "deseq2_init still passes a literal empty design-model argument",
    )
    check("{input[1]}" in block, "deseq2_init script must pass the declared samples input")


def assert_model_wiring(text):
    rules, _ = parse_source_rules(text)
    block = rules["deseq2_init"]["block"]
    check('\\"{config.diffexp_model}\\"' in block, "diffexp_model is not wired into deseq2_init")


def assert_pca_wiring(text):
    rules, _ = parse_source_rules(text)
    check("pca" in rules, "pca scatter rule missing")
    check(
        not any(
            n in rules for n in ("pca_treatment_1", "pca_treatment_2", "pca_jointly_handled")
        ),
        "explicit pca rules still exist instead of a scatter driven by pca_variables",
    )
    block = rules["pca"]["block"]
    check(
        'values_from = "config.pca_variables"' in block,
        "pca rule does not scatter over config.pca_variables",
    )
    check('output = ["results/pca.{variable}.svg"]' in block, "pca output template changed")
    check('"{variable}"' in rules["pca"]["script"], "pca script does not receive {variable}")
    # deseq2.R must index per-contrast lists by contrast id (multi-contrast fix)
    assert_deseq2_script_indexing(read_text(os.path.join(ROOT, "scripts", "deseq2.R")))


def assert_deseq2_script_indexing(d2):
    check("contrast_vofs[[idx]]" in d2, "deseq2.R does not index contrast_vofs by contrast id")
    check("contrast_levels[[idx]]" in d2, "deseq2.R does not index contrast_levels by contrast id")


def assert_ref_wiring(text):
    rules, _ = parse_source_rules(text)
    for rule in ("get_genome", "get_annotation"):
        sh = rules[rule]["shell"]
        for key in ("ref_species", "ref_release", "ref_build"):
            check(
                "{config.%s}" % key in sh,
                "{} shell does not use config.{}".format(rule, key),
            )
        check("release-114" not in sh, "{} shell hardcodes release-114".format(rule))
        check("Homo_sapiens.GRCh38" not in sh, "{} shell hardcodes a human filename".format(rule))
        check("fasta/homo_sapiens" not in sh and "gtf/homo_sapiens" not in sh,
              "{} shell hardcodes the human species path".format(rule))
        for var in ("${species}", "${build}", "${release}"):
            check(var in sh, "{} URL derivation lacks {}".format(rule, var))
        check('build" = "GRCh37"' in sh, "{} lacks GRCh37 special case".format(rule))
        if rule == "get_genome":
            check(
                'if [ "$build" = "GRCh37" ] && [ "$release" -ge 81 ]; then' in sh
                and 'branch="grch37/"' in sh,
                "get_genome lacks exact release >= 81 GRCh37 branch threshold",
            )
            check(
                'base_url="https://ftp.ensembl.org/pub/${branch}release-${release}"' in sh,
                "get_genome lacks derived branch/release base URL",
            )
            check(
                'spec="${build}"' in sh
                and 'if [ "$release" -le 75 ]; then' in sh
                and 'spec="${build}.${release}"' in sh,
                "get_genome lacks exact release <= 75 filename suffix rule",
            )
        else:
            check(
                'if [ "$build" = "GRCh37" ]; then' in sh
                and 'if [ "$release" -ge 81 ]; then' in sh
                and 'branch="grch37/"' in sh,
                "get_annotation lacks exact release >= 81 GRCh37 branch threshold",
            )
            check(
                'base_url="https://ftp.ensembl.org/pub/${branch}release-${release}"' in sh,
                "get_annotation lacks derived branch/release base URL",
            )
            check(
                "release-${gtf_release}" not in sh,
                "get_annotation must keep release-${release} in the URL directory",
            )
            check(
                "gtf_release=87" in sh and '[ "$release" -gt 87 ]' in sh,
                "get_annotation lacks GRCh37 GTF release-87 mapping",
            )
        check("source_file=" in sh, "{} shell lacks download source provenance marker".format(rule))
        check("invalid ref_" in sh, "{} shell lacks fail-fast ref_* validation".format(rule))


def assert_annotation_https(text):
    rules, _ = parse_source_rules(text)
    sh = rules["get_annotation"]["shell"]
    check("ftp://" not in sh, "get_annotation shell contains ftp://")
    check(
        'base_url="https://ftp.ensembl.org/pub/${branch}release-${release}"' in sh
        and 'branch="grch37/"' in sh,
        "get_annotation does not derive HTTPS Ensembl (GRCh38/GRCh37) URLs",
    )


def assert_strict_shells(text=None):
    rules, _ = parse_source_rules(text)
    missing = []
    for name, rule in sorted(rules.items()):
        if rule["shell"] and "set -euo pipefail" not in rule["shell"]:
            missing.append(name)
    check(not missing, "shell rules missing set -euo pipefail: " + ", ".join(missing))
    for name, rule in sorted(rules.items()):
        sh = rule["shell"]
        check("|| true" not in sh, "{} shell contains || true".format(name))
        check("touch " not in sh, "{} shell creates outputs with touch".format(name))


def assert_stale_cleanup(text=None):
    rules, _ = parse_source_rules(text)
    required = {
        "fastp_pe": ["rm -f", "gzip -t"],
        "fastp_se": ["rm -f", "gzip -t"],
        "multiqc": ["rm -f", "grep -qi '<html'"],
        "bwa_index": ["mktemp -d work/bwa_index.", "trap ", "mv -f"],
        "genome_faidx": ["samtools faidx -o", "rm -f"],
        "get_sra": ["rm -f", "head -c 1"],
        "star_align": ["rm -f", "N_unmapped", "Uniquely mapped reads %"],
        "star_align_raw": ["rm -f", "N_unmapped", "Uniquely mapped reads %"],
        "star_align_se": ["rm -f", "N_unmapped", "Uniquely mapped reads %"],
        "star_align_se_raw": ["rm -f", "N_unmapped", "Uniquely mapped reads %"],
        "rseqc_junction_annotation": ['rm -f "$out" "$log"', "No splice junction found"],
        "rseqc_junction_saturation": ['rm -f "$out" "$log"', "%PDF"],
        "rseqc_stat": ['rm -f "$out" "$log"', "trap "],
        "rseqc_infer": ['rm -f "$out" "$log"', "trap "],
        "rseqc_innerdis": ['rm -f "$out" "$log"', "mktemp -d", 'prefix="$SCRATCH/'],
        "rseqc_readdis": ['rm -f "$out" "$log"', "trap "],
        "rseqc_readdup": ['rm -f "$out" "$log"', "%PDF"],
        "rseqc_readgc": ['rm -f "$out" "$log"', "%PDF"],
    }
    order_markers = {
        "fastp_pe": "fastp --thread",
        "fastp_se": "fastp --thread",
        "multiqc": "multiqc --no-data-dir",
        "genome_faidx": "samtools faidx -o",
        "get_sra": "fasterq-dump",
        "star_align": "STAR --runThreadN",
        "star_align_raw": "STAR --runThreadN",
        "star_align_se": "STAR --runThreadN",
        "star_align_se_raw": "STAR --runThreadN",
        "rseqc_junction_annotation": "junction_annotation.py",
        "rseqc_junction_saturation": "junction_saturation.py",
        "rseqc_stat": "bam_stat.py",
        "rseqc_infer": "infer_experiment.py",
        "rseqc_innerdis": "inner_distance.py",
        "rseqc_readdis": "read_distribution.py",
        "rseqc_readdup": "read_duplication.py",
        "rseqc_readgc": "read_GC.py",
    }
    for name, markers in required.items():
        check(name in rules, "missing rule " + name)
        sh = rules[name]["shell"]
        for marker in markers:
            check(marker in sh, "{} shell missing required marker: {}".format(name, marker))
        if name in order_markers:
            check(
                sh.index("rm -f") < sh.index(order_markers[name]),
                "{} does not clear stale outputs before invoking the tool".format(name),
            )


def audit_env_specs(env_texts=None):
    env_dir = os.path.join(ROOT, "envs")
    if env_texts is None:
        env_texts = {}
        for fn in sorted(os.listdir(env_dir)):
            if fn.endswith(".yaml") or fn.endswith(".yml"):
                env_texts["envs/" + fn] = read_text(os.path.join(env_dir, fn))
    rules, text = parse_source_rules()
    used_envs = set()
    for name, rule in rules.items():
        check(rule["env"], "rule {} has no conda environment".format(name))
        check(rule["env"] in env_texts, "rule {} references missing env {}".format(name, rule["env"]))
        used_envs.add(rule["env"])
    for rel in sorted(env_texts):
        tmp = tempfile.NamedTemporaryFile("w", suffix=".yaml", delete=False)
        try:
            tmp.write(env_texts[rel])
            tmp.close()
            channels, deps = parse_env_yaml(tmp.name)
        finally:
            os.unlink(tmp.name)
        check(deps, "env {} has no dependencies".format(rel))
        check(set(channels) <= ALLOWED_CHANNELS, "env {} has disallowed channels: {}".format(rel, channels))
        check("nodefaults" in channels, "env {} does not exclude defaults (nodefaults)".format(rel))
        for dep in deps:
            check(PIN_RE.match(dep), "env {} has unpinned/malformed dependency: {!r}".format(rel, dep))
        check(rel in used_envs, "env {} is not referenced by any rule".format(rel))
        check(not re.search(r"pip\s*:", env_texts[rel]), "env {} contains a pip section".format(rel))
    check("envs/curl.yaml" in env_texts, "curl conda env missing")
    check("r-cli =3.6.5" in env_texts.get("envs/biomart.yaml", ""), "biomart env lacks pinned direct r-cli")
    # no container backends or residual directives
    for label, body in [("main.oxoflow", text)] + list(env_texts.items()):
        for bad in ("docker", "singularity", "apptainer", "podman"):
            check(
                not re.search(r"\b" + bad + r"\b", body, re.I),
                "{} contains residual container keyword '{}'".format(label, bad),
            )
    for fn in sorted(os.listdir(os.path.join(ROOT, "scripts"))):
        p = os.path.join(ROOT, "scripts", fn)
        if not os.path.isfile(p):
            continue
        body = read_text(p)
        for bad in ("docker", "singularity"):
            check(bad not in body.lower(), "scripts/{} contains '{}'".format(fn, bad))


def assert_env_pins(env_texts=None):
    audit_env_specs(env_texts)


def validate_doc_claims(readme, meta):
    """Guards for qualified tool-version claims and accurate usability docs."""
    # Flatten prose and code comments so multi-line/comment-wrapped claims
    # can be checked as single phrases.
    raw = " ".join(ln.strip().lstrip("#").strip() for ln in readme.splitlines())
    flat = " ".join(raw.split())
    meta_desc = meta.get("description", "")
    # Tool-version claims must be qualified, not "same tool versions": the
    # biomaRt stack differs from upstream v3.1.2 (biomaRt 2.68 only).
    check("same tool versions" not in readme.lower(),
          "README still claims same tool versions as upstream")
    check("same tool versions" not in meta_desc.lower(),
          "metadata.json still claims same tool versions as upstream")
    check("tool-version deviations" in flat and "biomaRt 2.62.0" in flat and "2.68" in flat,
          "README missing qualified tool-version deviation note")
    check("tool-version deviations" in meta_desc and "biomaRt 2.62.0" in meta_desc
          and "2.68" in meta_desc,
          "metadata description missing qualified biomaRt deviation note")
    for pin in ("biomaRt 2.62.0", "r-tidyverse 2.0.0", "r-dbplyr 2.5.0", "r-cli 3.6.5"):
        check(pin in flat, "README missing biomaRt stack pin: " + pin)
    check({"bioconductor-biomart", "r-tidyverse", "r-dbplyr", "r-cli"}
          <= set(meta.get("tools", [])),
          "metadata tools missing part of the biomaRt stack")

    # Offline wording: no reference/biomaRt network, but first-run conda env
    # creation still applies; name which overrides skip which network call.
    check("(no network" not in readme.lower(),
          "README still calls the tiny workflow 'no network'")
    check("no Ensembl or biomaRt requests" in flat,
          "README tiny workflow must say no Ensembl/biomaRt requests")
    check("The first run still creates the content-addressed conda environments, "
          "so air-gapped hosts must pre-stage them first" in flat,
          "README must state first-run conda env creation / pre-stage for air-gapped hosts")
    check("Set both genome_fasta and annotation_gtf to local files to skip the Ensembl downloads"
          in flat,
          "README must state both genome_fasta and annotation_gtf skip Ensembl")
    check("conda environments must already be pre-staged on air-gapped hosts" in flat,
          "README offline note must mention pre-staged conda envs")

    # units_file drives count_matrix only; per-unit metadata is metadata_file.
    check("unit sheet used by count-matrix and the per-unit rules" not in flat,
          "README still claims units_file drives the per-unit rules")
    check("the unit sheet read by `count_matrix`" in flat,
          "README must say units_file is read by count_matrix")
    check("values are read only from this sheet" in flat,
          "README must state per-unit fastp/SRA metadata come only from metadata_file")
    check("units_file only feeds count_matrix" in flat,
          "README recipe must note units_file only feeds count_matrix")

    # Default-design guidance: replication alone is insufficient; the batch
    # effect must not be confounded with treatment, and a preflight exists.
    check("Replication alone is not sufficient" in flat,
          "README must state replication alone does not guarantee full rank")
    check("not collinear (confounded) with the treatment terms" in flat,
          "README must state the unconfounded batch/effect requirement")
    check("jointly_handled2 == treatment_1treated" in flat and "rank 4" in flat,
          "README missing the confounded-batch 8-sample counterexample")
    check("Rscript scripts/check-design.R" in flat,
          "README must document the scripts/check-design.R preflight")
    check("so the interaction column is not all zero and the model matrix is full rank"
          not in flat,
          "README still claims replication alone makes the model matrix full rank")
    check("either include every combination with replicates or set" not in flat,
          "README still states the false replication-sufficiency rule")

    # Strandedness source: [config] units_file feeds count_matrix; metadata_file
    # supplies only fastp_adapters/fastp_extra/sra.
    check("count_matrix` reads it (with `sample_name`/`unit_name`) from `[config] units_file`"
          in flat,
          "README must say count_matrix reads strandedness from units_file")
    check("not from `[workflow] metadata_file`" in flat,
          "README must say strandedness is not read from metadata_file")
    meta_row = next((ln for ln in readme.splitlines() if ln.startswith("| `metadata_file`")), "")
    units_row = next((ln for ln in readme.splitlines() if ln.startswith("| `units_file`")), "")
    check(meta_row and "strandedness" not in meta_row,
          "README metadata_file row must not claim strandedness")
    check("fastp_adapters" in meta_row and "sra" in meta_row,
          "README metadata_file row should list fastp/SRA metadata")
    check(units_row and "strandedness" in units_row,
          "README units_file row must mention strandedness")
    check("the count-matrix sample/unit/strandedness mapping comes from [config] units_file"
          in meta_desc,
          "metadata description must attribute strandedness mapping to [config] units_file")
    check("Per-unit fastp overrides and SRA accessions come from the metadata sheet"
          in meta_desc,
          "metadata description must scope metadata_file to fastp/SRA metadata")
    check("SRA accessions, strandedness) comes from the metadata sheet" not in meta_desc,
          "metadata description still attributes strandedness to metadata_file")

    # RSeQC rule count wording/label (the suite executes all eight rules).
    check(re.search(r"all eight\s+RSeQC tools", readme) is not None,
          "README must say all eight RSeQC tools")
    check("all seven" not in flat.lower(),
          "README still says seven RSeQC tools")
    qc = read_text(os.path.join(ROOT, "test", "qc_checks.py"))
    check("RSeQC 7 rules" not in qc,
          "qc_checks.py still labels the RSeQC suite as 7 rules")


def assert_metadata_and_docs():
    meta = json.loads(read_text(os.path.join(ROOT, "metadata.json")))
    rules, _ = parse_source_rules()
    info = run_oxo(["info", "main.oxoflow", "--json"])
    check(info.returncode == 0, "oxo-flow info failed: " + info.stderr[-500:])
    inf = json.loads(info.stdout)
    check(
        meta["rule_count"] == len(rules) == inf["rule_count"],
        "metadata rule_count {} != authored {} != info {}".format(
            meta["rule_count"], len(rules), inf["rule_count"]
        ),
    )
    check("pca_treatment_1" in meta["scope"], "metadata scope missing generated pca rule")
    check(">= 0.17.0" in meta["installation"]["engine"], "metadata engine requirement not updated")
    readme = read_text(os.path.join(ROOT, "README.md"))
    for needle in (
        "samples_file",
        "diffexp_model",
        "pca_variables",
        "ref_species",
        "curl 8.14.1",
        "0.17.0",
    ):
        check(needle in readme, "README missing updated claim: " + needle)
    for stale in ("does not substitute `{variable}`", "pca_labels", "reference download uses system"):
        check(stale not in readme, "README still contains stale text: " + stale)
    fidelity = readme[readme.index("## Fidelity"):]
    check("derived from `ref_species`" in fidelity, "fidelity table lacks ref URL derivation")
    check("scatter over `pca_variables`" in fidelity, "fidelity table lacks pca scatter")
    # Wiring guards for the metadata/strandedness attribution.
    main_text = read_text(os.path.join(ROOT, "main.oxoflow"))
    used_meta = set(re.findall(r"\{meta\.([A-Za-z0-9_]+)\}", main_text))
    check(used_meta == {"sra", "fastp_adapters", "fastp_extra"},
          "unexpected {meta.*} bindings consumed by workflow: " + str(sorted(used_meta)))
    check("{meta.strandedness}" not in main_text,
          "main.oxoflow must not consume {meta.strandedness}")
    check("{config.units_file}" in rules["count_matrix"]["block"],
          "count_matrix rule must pass {config.units_file} (strandedness source)")
    validate_doc_claims(readme, meta)


def statuses(plan, names):
    by = plan_by_name(plan)
    return {n: by[n]["status"] if n in by else "absent" for n in names}


def check_gate_matrix():
    default = plan_by_name(dry_run_json(samples="first:1")["plan"])
    # default wiring
    expected_default = {
        "fastp_pe_units_A-lane1": "run",
        "fastp_se_units_A-lane1": "skip",
        "star_align_units_A-lane1": "run",
        "star_align_raw_units_A-lane1": "skip",
        "star_align_se_units_A-lane1": "skip",
        "star_align_se_raw_units_A-lane1": "skip",
        "bwa_index": "skip",
        "genome_faidx": "skip",
        "pca_treatment_1": "run",
        "pca_treatment_2": "run",
        "pca_jointly_handled": "run",
    }
    got = {k: default.get(k, {}).get("status", "absent") for k in expected_default}
    check(got == expected_default, "default gate statuses changed: {}".format(got))
    check(not any(n.startswith("get_sra") for n in default), "get_sra should have no instances when metadata sra is empty")

    def override(**cfg):
        return plan_by_name(dry_run_json(cfg, samples="first:1")["plan"])

    p = override(trimming_activate="false")
    check(p["star_align_raw_units_A-lane1"]["status"] == "run", "trimming off: star_align_raw not active")
    check(p["star_align_units_A-lane1"]["status"] == "skip", "trimming off: star_align still active")
    check(p["fastp_pe_units_A-lane1"]["status"] == "skip", "trimming off: fastp_pe still active")
    check(p["fastp_se_units_A-lane1"]["status"] == "skip", "trimming off: fastp_se still active")

    p = override(single_end="true")
    check(p["fastp_se_units_A-lane1"]["status"] == "run", "single_end: fastp_se not active")
    check(p["fastp_pe_units_A-lane1"]["status"] == "skip", "single_end: fastp_pe still active")
    check(p["star_align_se_units_A-lane1"]["status"] == "run", "single_end: star_align_se not active")
    for v in ("star_align_units_A-lane1", "star_align_raw_units_A-lane1", "star_align_se_raw_units_A-lane1"):
        check(p[v]["status"] == "skip", "single_end: {} still active".format(v))

    p = override(single_end="true", trimming_activate="false")
    check(p["star_align_se_raw_units_A-lane1"]["status"] == "run", "SE raw variant not active")
    for v in ("star_align_se_units_A-lane1", "star_align_units_A-lane1", "star_align_raw_units_A-lane1"):
        check(p[v]["status"] == "skip", "SE raw: {} still active".format(v))

    p = override(bwa_index_activate="true", genome_faidx_activate="true")
    check(p["bwa_index"]["status"] == "run", "bwa_index_activate did not activate bwa_index")
    check(p["genome_faidx"]["status"] == "run", "genome_faidx_activate did not activate genome_faidx")

    p = override(pca_activate="false")
    for name in ("pca_treatment_1", "pca_treatment_2", "pca_jointly_handled"):
        check(p[name]["status"] == "skip", "pca_activate=false did not skip " + name)

    p = override(pca_variables="treatment_1")
    check(
        sorted(n for n in p if n.startswith("pca_")) == ["pca_treatment_1"],
        "pca_variables override did not change generated pca rules: {}".format(
            sorted(n for n in p if n.startswith("pca_"))
        ),
    )
    p = override(pca_variables="treatment_2,jointly_handled")
    check(
        sorted(n for n in p if n.startswith("pca_")) == ["pca_jointly_handled", "pca_treatment_2"],
        "pca_variables list override not respected",
    )

    # multi-contrast scatter
    p = override(
        contrasts="treatment_1,treatment_2",
        contrast_variables="treatment_1,treatment_2",
        contrast_levels="treated,treated",
    )
    for c in ("treatment_1", "treatment_2"):
        check("deseq2_" + c in p and p["deseq2_" + c]["status"] == "run",
              "multi-contrast missing deseq2_" + c)
        check("gene_2_symbol_diffexp_" + c in p,
              "multi-contrast missing gene_2_symbol_diffexp_" + c)

    # ref URL rendering through the real engine
    p = override(
        ref_species="mus_musculus",
        ref_release="114",
        ref_build="GRCm39",
        genome_fasta="test/fixtures/reference/genome.fa",
        annotation_gtf="test/fixtures/reference/genes.gtf",
    )
    gcmd = p["get_genome"]["command"]
    acmd = p["get_annotation"]["command"]
    for cmd, label in ((gcmd, "get_genome"), (acmd, "get_annotation")):
        check('species="mus_musculus"' in cmd, label + " did not receive alternate ref_species")
        check('release="114"' in cmd, label + " did not receive ref_release")
        check('build="GRCm39"' in cmd, label + " did not receive alternate ref_build")
        check("release-114" not in cmd, label + " rendered a hardcoded release")
    p = override()
    for cmd, label in ((p["get_genome"]["command"], "get_genome"), (p["get_annotation"]["command"], "get_annotation")):
        check('species="homo_sapiens"' in cmd, "default " + label + " species rendering changed")
        check('release="114"' in cmd, "default " + label + " release rendering changed")
        check('build="GRCh38"' in cmd, "default " + label + " build rendering changed")

    # Missing local overrides fail closed at plan time on 0.38+ (the URLs are
    # still rendered in the shell, but the dry-run refuses a missing source).
    missing_ref = run_oxo([
        "dry-run", "main.oxoflow", "--json", "--samples", "first:1",
        "--arg", "genome_fasta=/nonexistent/local.fa",
        "--arg", "annotation_gtf=/nonexistent/local.gtf",
    ])
    check(missing_ref.returncode != 0,
          "missing local genome/annotation overrides did not fail closed")
    check("/nonexistent/local.fa" in (missing_ref.stderr + missing_ref.stdout)
          and "/nonexistent/local.gtf" in (missing_ref.stderr + missing_ref.stdout),
          "missing local override blocker does not name both paths: "
          + (missing_ref.stderr + missing_ref.stdout)[-800:])

    # samples_file override wiring
    dry = dry_run_json({"samples_file": "test/fixtures/samples_alt.tsv"}, samples="first:1")
    init = plan_by_name(dry["plan"])["deseq2_init"]
    check(
        init["inputs_expanded"] == ["results/counts/all.tsv", "test/fixtures/samples_alt.tsv"],
        "samples_file override not reflected in deseq2_init inputs: {}".format(init["inputs_expanded"]),
    )
    missing = run_oxo([
        "dry-run", "main.oxoflow", "--json", "--samples", "first:1",
        "--arg", "samples_file=/tmp/oxo-missing-samples.tsv",
    ])
    check(missing.returncode != 0,
          "missing samples_file override did not fail closed")
    check(
        "/tmp/oxo-missing-samples.tsv" in (missing.stderr + missing.stdout),
        "missing samples_file override not reported as a missing input: "
        + (missing.stderr + missing.stdout)[-800:],
    )


def check_metadata_workflow():
    """Temp workflow copy with per-unit metadata: get_sra gate + fastp values."""
    work = tempfile.mkdtemp(prefix="oxo-meta-wf-")
    try:
        shutil.copy(os.path.join(ROOT, "main.oxoflow"), os.path.join(work, "main.oxoflow"))
        shutil.copytree(os.path.join(ROOT, "config"), os.path.join(work, "config"))
        for d in ("scripts", "envs", "test"):
            os.symlink(os.path.join(ROOT, d), os.path.join(work, d))
        units = os.path.join(work, "config", "units.tsv")
        lines = read_text(units).splitlines()
        out = []
        for ln in lines:
            cols = ln.split("\t")
            if cols[0] == "A-lane1":
                cols[5] = "SRR123"
                cols[6] = "--adapter_sequence=CUSTOM"
                cols[7] = "--custom_extra"
            out.append("\t".join(cols))
        with open(units, "w", encoding="utf-8") as fh:
            fh.write("\n".join(out) + "\n")

        raw = os.path.join(work, "raw")
        p = run_oxo(
            [
                "dry-run",
                os.path.join(work, "main.oxoflow"),
                "--json",
                "--samples",
                "A-lane1,B-lane1",
                "--arg",
                "sra_accessions=1",
                "--arg",
                "raw_dir=" + raw,
            ],
            cwd=work,
        )
        check(p.returncode == 0, "metadata workflow dry-run failed: " + p.stderr[-1000:])
        plan = plan_by_name(json.loads(p.stdout)["plan"])
        check("get_sra_units_A-lane1" in plan, "get_sra did not activate for sra-bearing unit")
        check(plan["get_sra_units_A-lane1"]["status"] == "run", "get_sra A-lane1 not runnable")
        check("SRR123" in plan["get_sra_units_A-lane1"]["command"], "get_sra command missing metadata accession")
        check("get_sra_units_B-lane1" not in plan, "get_sra activated for unit without sra metadata")
        cmd_a = plan["fastp_pe_units_A-lane1"]["command"]
        check("--adapter_sequence=CUSTOM" in cmd_a and "--custom_extra" in cmd_a,
              "fastp per-unit metadata not rendered for A-lane1")
        cmd_b = plan["fastp_pe_units_B-lane1"]["command"]
        check("--detect_adapter_for_pe" in cmd_b and "--trim_poly_x" in cmd_b,
              "fastp global fallback not rendered for empty metadata row")

        # master switch off -> no get_sra instances
        p = run_oxo(
            [
                "dry-run",
                os.path.join(work, "main.oxoflow"),
                "--json",
                "--samples",
                "A-lane1,B-lane1",
                "--arg",
                "raw_dir=" + raw,
            ],
            cwd=work,
        )
        check(p.returncode == 0, "metadata workflow dry-run (switch off) failed")
        plan2 = plan_by_name(json.loads(p.stdout)["plan"])
        check(not any(n.startswith("get_sra") for n in plan2),
              "get_sra activated although sra_accessions is empty")
    finally:
        cleanup(work)


def expect_failure(label, fn, *args, **kwargs):
    try:
        fn(*args, **kwargs)
    except CheckFailure:
        return
    fail("mutation not caught: {} passed unexpectedly".format(label))


def check_mutations():
    rules, text = parse_source_rules()
    # 1. hardcode samples_file
    mut = text.replace(
        'input = ["results/counts/all.tsv", "{config.samples_file}"]',
        'input = ["results/counts/all.tsv", "config/samples.tsv"]',
        1,
    )
    check(mut != text, "mutation setup failed: samples_file")
    expect_failure("samples_file hardcoded", assert_deseq2_init_wiring, mut)

    # 2. literal empty diffexp_model
    mut = text.replace('\\"{config.diffexp_model}\\"', '\\"\\"', 1)
    check(mut != text, "mutation setup failed: diffexp_model")
    expect_failure("literal empty diffexp_model", assert_model_wiring, mut)

    # 3. pca_variables ignored (fixed values instead of scatter)
    mut = text.replace(
        'scatter = { variable = "variable", values_from = "config.pca_variables" }',
        'scatter = { variable = "variable", values = ["treatment_1", "treatment_2", "jointly_handled"] }',
        1,
    )
    check(mut != text, "mutation setup failed: pca_variables")
    expect_failure("pca_variables fixed values", assert_pca_wiring, mut)

    # 4. hardcoded reference URL
    mut = text.replace(
        'base_url="https://ftp.ensembl.org/pub/${branch}release-${release}"',
        'base_url="https://ftp.ensembl.org/pub/release-114" # hardcoded',
        1,
    )
    check(mut != text, "mutation setup failed: hardcoded URL")
    expect_failure("hardcoded reference URL", assert_ref_wiring, mut)

    # 5. annotation URL back to FTP
    idx = text.index('name = "get_annotation"')
    mut = text[:idx] + text[idx:].replace(
        'base_url="https://ftp.ensembl.org/pub/${branch}release-${release}"',
        'base_url="ftp://ftp.ensembl.org/pub/${branch}release-${release}"',
        1,
    )
    check(mut != text, "mutation setup failed: annotation ftp")
    expect_failure("annotation FTP URL", assert_annotation_https, mut)

    # 6. remove strict mode from one shell (fastp_pe)
    mut = text.replace('shell = """\nset -euo pipefail\nmkdir -p logs/trimmed', 'shell = """\nmkdir -p logs/trimmed', 1)
    check(mut != text, "mutation setup failed: strict mode")
    expect_failure("missing set -euo pipefail", assert_strict_shells, mut)

    # 7. remove stale cleanup from fastp_pe
    block_start = text.index('name = "fastp_pe"')
    block_end = text.index('[[rules]]', block_start)
    block = text[block_start:block_end]
    mut_block = re.sub(r'(?m)^rm -f[^\n]*\n', "", block)
    check(mut_block != block, "mutation setup failed: stale cleanup")
    mut = text[:block_start] + mut_block + text[block_end:]
    expect_failure("missing fastp stale cleanup", assert_stale_cleanup, mut)

    # 8. unpinned env dependency
    env_texts = {}
    for fn in sorted(os.listdir(os.path.join(ROOT, "envs"))):
        if fn.endswith(".yaml"):
            env_texts["envs/" + fn] = read_text(os.path.join(ROOT, "envs", fn))
    env_texts["envs/curl.yaml"] = env_texts["envs/curl.yaml"].replace("curl =8.14.1", "curl")
    expect_failure("unpinned env dependency", assert_env_pins, env_texts)

    # 8b. GRCh37 genome branch threshold reverted (>= 81 -> all GRCh37)
    idx_g = text.index('name = "get_genome"')
    idx_next = text.index('[[rules]]', idx_g)
    blk = text[idx_g:idx_next]
    mut_blk = blk.replace(
        'if [ "$build" = "GRCh37" ] && [ "$release" -ge 81 ]; then',
        'if [ "$build" = "GRCh37" ]; then',
        1,
    )
    check(mut_blk != blk, "mutation setup failed: GRCh37 branch threshold")
    mut = text[:idx_g] + mut_blk + text[idx_next:]
    expect_failure("GRCh37 genome branch threshold reverted", assert_ref_wiring, mut)

    # 8c. genome release <= 75 filename suffix threshold reverted
    mut_blk = blk.replace(
        'if [ "$release" -le 75 ]; then',
        'if [ "$release" -lt 75 ]; then',
        1,
    )
    check(mut_blk != blk, "mutation setup failed: release <= 75 threshold")
    mut = text[:idx_g] + mut_blk + text[idx_next:]
    expect_failure("genome release <= 75 suffix threshold reverted", assert_ref_wiring, mut)

    # 8d. annotation directory reverted to the mapped gtf_release
    idx_a = text.index('name = "get_annotation"')
    idx_next_a = text.index('[[rules]]', idx_a)
    blk_a = text[idx_a:idx_next_a]
    mut_blk_a = blk_a.replace(
        'base_url="https://ftp.ensembl.org/pub/${branch}release-${release}"',
        'base_url="https://ftp.ensembl.org/pub/${branch}release-${gtf_release}"',
        1,
    )
    check(mut_blk_a != blk_a, "mutation setup failed: annotation directory release")
    mut = text[:idx_a] + mut_blk_a + text[idx_next_a:]
    expect_failure("annotation directory mapped to gtf_release", assert_ref_wiring, mut)

    # 8b. rseqc_innerdis writes to the shared results prefix again (side output)
    block_start = text.index('name = "rseqc_innerdis"')
    block_end = text.index('[[rules]]', block_start)
    block = text[block_start:block_end]
    mut_block = block.replace('prefix="$SCRATCH/{sample}"', 'prefix="results/qc/rseqc/{sample}"', 1)
    check(mut_block != block, "mutation setup failed: innerdis scratch prefix")
    mut = text[:block_start] + mut_block + text[block_end:]
    expect_failure("innerdis shared prefix side output", assert_stale_cleanup, mut)

    # 9. multi-contrast indexing reverted in deseq2.R
    d2_path = os.path.join(ROOT, "scripts", "deseq2.R")
    orig = read_text(d2_path)
    mut_d2 = orig.replace("contrast_vofs[[idx]]", "contrast_vofs_arg")
    check(mut_d2 != orig, "deseq2.R mutation text did not change")
    expect_failure("multi-contrast indexing reverted", assert_deseq2_script_indexing, mut_d2)

    # 10. unqualified "same tool versions" doc claim restored in README
    readme = read_text(os.path.join(ROOT, "README.md"))
    meta = json.loads(read_text(os.path.join(ROOT, "metadata.json")))
    mut_readme = readme.replace(
        "equivalent analysis steps invoked through oxo-flow; tool-version deviations "
        "from upstream are documented in [Fidelity](#fidelity) (e.g. biomaRt 2.62.0 "
        "vs upstream 2.68).",
        "same tool versions and equivalent analysis steps, invoked through oxo-flow.",
        1,
    )
    check(mut_readme != readme, "mutation setup failed: same-tool-versions claim")
    expect_failure("README same-tool-versions claim restored",
                   validate_doc_claims, mut_readme, meta)

    # 11. strandedness misattributed to metadata_file in metadata.json
    mut_meta = json.loads(json.dumps(meta))
    old_attr = (
        "Per-unit fastp overrides and SRA accessions come from the metadata sheet "
        "([workflow] metadata_file, default config/units.tsv); the count-matrix "
        "sample/unit/strandedness mapping comes from [config] units_file "
        "(default config/units.tsv);"
    )
    wrong_attr = (
        "Per-unit metadata (fastp overrides, SRA accessions, strandedness) comes "
        "from the metadata sheet ([workflow] metadata_file, default config/units.tsv);"
    )
    check(old_attr in mut_meta["description"], "mutation setup failed: metadata attribution phrase")
    mut_meta["description"] = mut_meta["description"].replace(old_attr, wrong_attr, 1)
    expect_failure("metadata strandedness attributed to metadata_file",
                   validate_doc_claims, readme, mut_meta)


def main():
    env_snapshot = {}
    for fn in sorted(os.listdir(os.path.join(ROOT, "envs"))):
        if fn.endswith(".yaml"):
            env_snapshot["envs/" + fn] = read_text(os.path.join(ROOT, "envs", fn))
    text = read_text(os.path.join(ROOT, "main.oxoflow"))
    rules, _ = parse_source_rules(text)
    run_python_checks(
        [
            ("config keys all wired (no ignored knobs)", lambda: assert_config_keys_all_used(text)),
            ("deseq2_init samples_file/model wiring", lambda: assert_deseq2_init_wiring(text)),
            ("pca scatter + multi-contrast indexing static", lambda: assert_pca_wiring(text)),
            ("ref_* URL derivation static", lambda: assert_ref_wiring(text)),
            ("annotation HTTPS static", lambda: assert_annotation_https(text)),
            ("strict shells / no masking idioms", lambda: assert_strict_shells(text)),
            ("stale cleanup / validation markers", lambda: assert_stale_cleanup(text)),
            ("env specs pinned and container-free", lambda: assert_env_pins(env_snapshot)),
            ("metadata/README claims match reality", assert_metadata_and_docs),
            ("dry-run gate matrix + config overrides", check_gate_matrix),
            ("metadata-driven get_sra/fastp workflow", check_metadata_workflow),
            ("mutation self-tests (15 reverts caught)", check_mutations),
        ]
    )


if __name__ == "__main__":
    main()
