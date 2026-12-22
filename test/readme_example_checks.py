#!/usr/bin/env python3
"""Executed checks for the README example sheets and quickstart commands.

The documented examples are part of the user contract, so this module parses
them from README.md and exercises them with the real engine/scripts:
- samples.tsv / units.tsv examples: structure and self-consistency, plus an
  executed run of scripts/count-matrix.py on synthetic ReadsPerGene stubs
  for every documented unit (column set and replicate collapse asserted);
- cohort.tsv example: required name/samples header and unit list, engine
  dry-run --samples @cohort.tsv selects exactly those units and plans
  count_matrix/deseq2_init; a headerless sheet is rejected (negative
  control);
- documented cohort recipe: dry-run with the documented samples_file /
  units_file / local-reference overrides succeeds and wires both sheets;
  overriding units_file does not change per-unit fastp metadata (which is
  read from [workflow] metadata_file, as documented);
- quickstart commands: the sample-scoped subset (-t fastp_pe --samples
  first:2) plans only the selected units, -t deseq2 plans the full cohort,
  and the old failing -t deseq2 --samples first:2 command is gone.

The R-side executed checks for the documented sheets (default-design
model-matrix full-rank guard, deseq2-init.R run, rank-deficient/coverage
failure controls) live in test/r_stub_checks.R.
"""
import json
import os
import subprocess
import sys

from testlib import (
    ROOT,
    check,
    cleanup,
    dry_run_json,
    make_tempdir,
    plan_by_name,
    read_text,
    run_oxo,
    run_python_checks,
)

PYTHON = os.environ.get("PYTHON", sys.executable)
COUNT_MATRIX = os.path.join(ROOT, "scripts", "count-matrix.py")
_EXAMPLES = None


def fenced_blocks(text):
    """Return [(lang, [lines...]), ...] for Markdown fenced code blocks."""
    blocks = []
    lines = text.splitlines()
    i = 0
    while i < len(lines):
        if lines[i].startswith("```"):
            lang = lines[i][3:].strip()
            body = []
            i += 1
            while i < len(lines) and not lines[i].startswith("```"):
                body.append(lines[i])
                i += 1
            blocks.append((lang, body))
            i += 1
        else:
            i += 1
    return blocks


def load_examples():
    global _EXAMPLES
    if _EXAMPLES is not None:
        return _EXAMPLES
    readme = read_text(os.path.join(ROOT, "README.md"))
    blocks = fenced_blocks(readme)
    tsv_blocks = [body for lang, body in blocks if lang == "tsv"]

    def pick(predicate, label):
        hits = [b for b in tsv_blocks if b and predicate(b[0].split("\t"))]
        check(
            len(hits) == 1,
            "README must contain exactly one {} tsv example block (found {})".format(
                label, len(hits)
            ),
        )
        return hits[0]

    samples_lines = pick(lambda h: h[0] == "sample_name", "samples.tsv")
    units_lines = pick(lambda h: h[0] == "unit_key", "units.tsv")
    cohort_lines = pick(lambda h: h == ["name", "samples"], "cohort.tsv")

    def rows(lines):
        return [ln.split("\t") for ln in lines if ln.strip() != ""]

    samples_rows = rows(samples_lines)
    units_rows = rows(units_lines)
    cohort_rows = rows(cohort_lines)
    commands = []
    for lang, body in blocks:
        if lang == "bash":
            commands.extend(
                ln.strip() for ln in body if ln.strip().startswith("oxo-flow ")
            )
    _EXAMPLES = {
        "readme": readme,
        "samples_header": samples_rows[0],
        "samples_rows": samples_rows[1:],
        "units_header": units_rows[0],
        "units_rows": units_rows[1:],
        "cohort_header": cohort_rows[0],
        "cohort_rows": cohort_rows[1:],
        "commands": commands,
    }
    return _EXAMPLES


def sample_names(ex):
    idx = ex["samples_header"].index("sample_name")
    return [r[idx] for r in ex["samples_rows"]]


def units_records(ex):
    header = ex["units_header"]
    return [dict(zip(header, r)) for r in ex["units_rows"]]


def cohort_units(ex):
    check(
        len(ex["cohort_rows"]) == 1,
        "README cohort.tsv example must have exactly one data row",
    )
    row = ex["cohort_rows"][0]
    check(row[0] == "units", "README cohort.tsv group name must be 'units'")
    return [u.strip() for u in row[1].split(",") if u.strip()]


def write_sheets(work, ex):
    samples = os.path.join(work, "samples.tsv")
    units = os.path.join(work, "units.tsv")
    cohort = os.path.join(work, "cohort.tsv")
    with open(samples, "w", encoding="utf-8") as fh:
        fh.write("\t".join(ex["samples_header"]) + "\n")
        for r in ex["samples_rows"]:
            fh.write("\t".join(r) + "\n")
    with open(units, "w", encoding="utf-8") as fh:
        fh.write("\t".join(ex["units_header"]) + "\n")
        for r in ex["units_rows"]:
            fh.write("\t".join(r) + "\n")
    with open(cohort, "w", encoding="utf-8") as fh:
        fh.write("\t".join(ex["cohort_header"]) + "\n")
        for r in ex["cohort_rows"]:
            fh.write("\t".join(r) + "\n")
    return samples, units, cohort


def dry_run(args):
    p = run_oxo(["dry-run", "main.oxoflow", "--json"] + list(args))
    check(
        p.returncode == 0,
        "dry-run {} failed: {}".format(" ".join(args), p.stderr[-1200:]),
    )
    return json.loads(p.stdout)


def selected_samples(plan):
    groups = plan.get("sample_groups") or []
    check(len(groups) == 1 and groups[0]["name"] == "units",
          "unexpected sample_groups in dry-run plan: {}".format(groups))
    return groups[0]["samples"]


def run_rule_names(plan):
    return {p["name"] for p in plan["plan"] if p.get("status") == "run"}


def check_examples_structure():
    ex = load_examples()
    readme = ex["readme"]
    check(
        ex["samples_header"]
        == ["sample_name", "treatment_1", "treatment_2", "jointly_handled"],
        "README samples.tsv header wrong: {}".format(ex["samples_header"]),
    )
    check(
        {"unit_key", "sample_name", "unit_name", "fq1", "fq2", "sra",
         "fastp_adapters", "fastp_extra", "strandedness"}
        <= set(ex["units_header"]),
        "README units.tsv header missing required columns: {}".format(ex["units_header"]),
    )
    check(ex["cohort_header"] == ["name", "samples"],
          "README cohort.tsv must show the required name/samples header")
    names = sample_names(ex)
    check(names == list("ABCDEFGH"),
          "README samples example should be the shipped A-H sheet, got {}".format(names))
    # Default design ~jointly_handled + treatment_1 * treatment_2:
    # every treatment_1 x treatment_2 combination must be replicated.
    combos = {}
    for row in ex["samples_rows"]:
        rec = dict(zip(ex["samples_header"], row))
        key = (rec["treatment_1"], rec["treatment_2"])
        combos[key] = combos.get(key, 0) + 1
    expected_combos = {
        ("untreated", "untreated"), ("untreated", "treated"),
        ("treated", "untreated"), ("treated", "treated"),
    }
    check(set(combos) == expected_combos and all(v >= 2 for v in combos.values()),
          "README default-design sample sheet must replicate all four treatment "
          "combinations (got {}); DESeq2 checkFullRank would reject it".format(combos))

    units = units_records(ex)
    keys = [u["unit_key"] for u in units]
    check(len(keys) == len(set(keys)), "README units.tsv has duplicate unit_key values")
    check(keys == cohort_units(ex),
          "README cohort.tsv must list every documented unit_key (in order): {} vs {}".format(
              cohort_units(ex), keys))
    check({u["sample_name"] for u in units} == set(names),
          "README units.tsv sample_name values must match the samples.tsv rows")
    check(all(u.get("strandedness") in ("yes", "reverse", "none") for u in units),
          "README units.tsv strandedness values must be yes/reverse/none")
    check("A-lane1" in keys and "A-lane2" in keys,
          "README units example should keep the technical-replicate lanes A-lane1/A-lane2")

    old_cmd = "-t deseq2 --samples first:2"
    check(old_cmd not in readme,
          "README still documents the failing '{}' command".format(old_cmd))
    check("oxo-flow run main.oxoflow -t fastp_pe --samples first:2" in ex["commands"],
          "README quickstart must document the working sample-scoped subset command")
    check("oxo-flow run main.oxoflow -t deseq2" in ex["commands"],
          "README quickstart must document the full-cohort DESeq2 target")
    check("--samples @cohort.tsv" in readme,
          "README recipe must show --samples @cohort.tsv")
    check("missing `name` and `samples` header" in readme
          or "required `name` and `samples` header" in readme,
          "README must state that cohort.tsv requires the name/samples header")


def check_cohort_selection():
    ex = load_examples()
    work = make_tempdir("oxo-readme-cohort-")
    try:
        _, _, cohort = write_sheets(work, ex)
        units = cohort_units(ex)
        plan = dry_run_json(samples="@" + cohort)
        check(selected_samples(plan) == units,
              "engine selected {} from README cohort.tsv, expected {}".format(
                  selected_samples(plan), units))
        runs = run_rule_names(plan)
        expected_fastp = {"fastp_pe_units_" + u for u in units}
        check({n for n in runs if n.startswith("fastp_pe_")} == expected_fastp,
              "README cohort.tsv did not select every documented unit for fastp_pe")
        check("count_matrix" in runs and "deseq2_init" in runs,
              "README cohort.tsv plan must include count_matrix and deseq2_init")
        cm = plan_by_name(plan["plan"])["count_matrix"]
        check(
            set(cm["inputs_expanded"])
            == {"results/star/{}/ReadsPerGene.out.tab".format(u) for u in units},
            "count_matrix inputs do not match README cohort units: {}".format(
                cm["inputs_expanded"]),
        )

        # Negative control: a headerless cohort sheet is rejected by the engine.
        headerless = os.path.join(work, "cohort-headerless.tsv")
        with open(headerless, "w", encoding="utf-8") as fh:
            fh.write("\t".join(ex["cohort_rows"][0]) + "\n")
        p = run_oxo(["dry-run", "main.oxoflow", "--json", "--samples", "@" + headerless])
        check(p.returncode != 0,
              "engine accepted a headerless @cohort.tsv sheet")
        check("missing 'name' column" in p.stderr,
              "headerless cohort error did not mention the required name column: "
              + p.stderr[-500:])
    finally:
        cleanup(work)


def check_documented_recipe():
    ex = load_examples()
    work = make_tempdir("oxo-readme-recipe-")
    try:
        samples, units, cohort = write_sheets(work, ex)
        units_list = cohort_units(ex)
        recipe_args = [
            "--samples", "@" + cohort,
            "samples_file=" + samples,
            "units_file=" + units,
            "raw_dir=test/fixtures/raw",
            "genome_fasta=test/fixtures/reference/genome.fa",
            "annotation_gtf=test/fixtures/reference/genes.gtf",
            "gene_symbol_map=test/fixtures/reference/gene_symbol_map.tsv",
        ]
        plan = dry_run(recipe_args)
        check(selected_samples(plan) == units_list,
              "documented recipe dry-run selected wrong units: {}".format(
                  selected_samples(plan)))
        by = plan_by_name(plan["plan"])
        check("deseq2_init" in by and by["deseq2_init"].get("status") == "run",
              "documented recipe did not plan deseq2_init")
        check(samples in by["deseq2_init"]["inputs_expanded"],
              "samples_file override not wired into deseq2_init: {}".format(
                  by["deseq2_init"]["inputs_expanded"]))
        check(
            set(by["count_matrix"]["inputs_expanded"])
            == {"results/star/{}/ReadsPerGene.out.tab".format(u) for u in units_list},
            "documented recipe count_matrix inputs wrong: {}".format(
                by["count_matrix"]["inputs_expanded"]),
        )
        check("get_genome" in by and by["get_genome"].get("inputs_expanded")
              == ["test/fixtures/reference/genome.fa"],
              "genome_fasta override not wired into get_genome")
        check("get_annotation" in by and by["get_annotation"].get("inputs_expanded")
              == ["test/fixtures/reference/genes.gtf"],
              "annotation_gtf override not wired into get_annotation")

        # Finding 5 behavior: overriding units_file feeds count_matrix only;
        # per-unit fastp metadata comes from [workflow] metadata_file, which
        # remains config/units.tsv (documented in README).
        custom_units = os.path.join(work, "units-custom.tsv")
        with open(custom_units, "w", encoding="utf-8") as fh:
            fh.write("\t".join(ex["units_header"]) + "\n")
            for row in ex["units_rows"]:
                rec = dict(zip(ex["units_header"], row))
                if rec["unit_key"] == "A-lane1":
                    rec["fastp_adapters"] = "--adapter_sequence=ACGT"
                fh.write("\t".join(rec[h] for h in ex["units_header"]) + "\n")
        custom_plan = dry_run(
            ["--samples", "@" + cohort,
             "samples_file=" + samples,
             "units_file=" + custom_units,
             "raw_dir=test/fixtures/raw"]
        )
        fastp = plan_by_name(custom_plan["plan"])["fastp_pe_units_A-lane1"]
        cmd = fastp.get("command") or ""
        check("--adapter_sequence=ACGT" not in cmd,
              "units_file override unexpectedly supplied per-unit fastp metadata "
              "(metadata_file must be the only source)")
        check("--detect_adapter_for_pe" in cmd,
              "fastp did not fall back to the global adapter default")
    finally:
        cleanup(work)


def check_quickstart_commands():
    ex = load_examples()
    check("oxo-flow run main.oxoflow -t fastp_pe --samples first:2" in ex["commands"],
          "missing documented sample-scoped subset command")
    plan = dry_run(["-t", "fastp_pe", "--samples", "first:2"])
    check(selected_samples(plan) == ["A-lane1", "A-lane2"],
          "subset command selected {}".format(selected_samples(plan)))
    runs = run_rule_names(plan)
    check(runs == {"fastp_pe_units_A-lane1", "fastp_pe_units_A-lane2"},
          "subset command ran unexpected rules: {}".format(sorted(runs)))
    check(not any(n in runs for n in ("count_matrix", "deseq2_init")),
          "sample-scoped subset must not plan count_matrix/deseq2_init")

    plan = dry_run(["-t", "deseq2"])
    units_list = cohort_units(ex)
    check(selected_samples(plan) == units_list,
          "-t deseq2 should use the full documented cohort: {}".format(
              selected_samples(plan)))
    runs = run_rule_names(plan)
    check({"count_matrix", "deseq2_init", "deseq2_treatment_1"} <= runs,
          "-t deseq2 plan is missing expected DESeq2 rules: {}".format(sorted(runs)))
    by = plan_by_name(plan["plan"])
    check(
        set(by["count_matrix"]["inputs_expanded"])
        == {"results/star/{}/ReadsPerGene.out.tab".format(u) for u in units_list},
        "-t deseq2 count_matrix inputs do not cover all documented units",
    )


def have_python_module(name):
    p = subprocess.run(
        [PYTHON, "-c", "import " + name],
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
    )
    return p.returncode == 0


def write_reads_per_gene(path, rows):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    lines = [
        "N_unmapped\t10\t10\t10",
        "N_multimapping\t5\t5\t5",
        "N_noFeature\t2\t2\t2",
        "N_ambiguous\t1\t1\t1",
    ]
    for gene, vals in rows:
        lines.append("\t".join([gene] + [str(v) for v in vals]))
    with open(path, "w", encoding="utf-8") as fh:
        fh.write("\n".join(lines) + "\n")


def check_count_matrix_readme_units():
    if not have_python_module("pandas"):
        print("SKIP: README units.tsv count-matrix check (pandas not installed in {})".format(PYTHON))
        return
    ex = load_examples()
    work = make_tempdir("oxo-readme-counts-")
    try:
        samples, units, _ = write_sheets(work, ex)
        units_list = units_records(ex)
        tabs = {}
        for k, rec in enumerate(units_list, start=1):
            unit = rec["unit_key"]
            tab = os.path.join(work, "star", unit, "ReadsPerGene.out.tab")
            # STAR file columns 2/3/4 = unstranded/read1/read2 values.
            write_reads_per_gene(
                tab,
                [("g1", [10 * k, 20 * k, 30 * k]), ("g2", [20 * k, 40 * k, 60 * k])],
            )
            tabs[unit] = tab
        # Feed A-lane2 after B-lane1 so collapse must merge non-adjacent lanes.
        order = [
            u["unit_key"] for u in units_list
        ]
        if "A-lane2" in order and "B-lane1" in order:
            order.remove("A-lane2")
            order.insert(order.index("B-lane1") + 1, "A-lane2")
        out = os.path.join(work, "all.tsv")
        log = os.path.join(work, "logs", "count.log")
        p = subprocess.run(
            [PYTHON, COUNT_MATRIX, units, out] + [tabs[u] for u in order] + [log],
            cwd=work,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            universal_newlines=True,
        )
        check(p.returncode == 0,
              "count-matrix.py failed on README units.tsv: " +
              (read_text(log) if os.path.exists(log) else p.stderr))
        rows = [ln.split("\t") for ln in read_text(out).splitlines()]
        names = sample_names(ex)
        check(rows[0] == ["gene"] + names,
              "count matrix header from README units wrong: {}".format(rows[0]))
        got = {r[0]: [int(x) for x in r[1:]] for r in rows[1:]}
        expected = {}
        for idx, rec in enumerate(units_list, start=1):
            strand = rec["strandedness"]
            mult = {"none": 1, "yes": 2, "reverse": 3}[strand]
            val = 10 * idx * mult
            expected[rec["sample_name"]] = expected.get(rec["sample_name"], 0) + val
        exp_g1 = [expected[s] for s in names]
        exp_g2 = [2 * v for v in exp_g1]
        check(got.get("g1") == exp_g1,
              "README units count-matrix g1 values wrong: {} != {}".format(
                  got.get("g1"), exp_g1))
        check(got.get("g2") == exp_g2,
              "README units count-matrix g2 values wrong: {} != {}".format(
                  got.get("g2"), exp_g2))
        check(not any(".tmp." in n for n in os.listdir(work)),
              "count-matrix.py left temp output")
    finally:
        cleanup(work)


def main():
    run_python_checks(
        [
            ("README example sheets/cohort/commands structure", check_examples_structure),
            ("README cohort.tsv engine selection + header guard", check_cohort_selection),
            ("README cohort recipe dry-run + units_file/metadata_file behavior", check_documented_recipe),
            ("README quickstart subset and -t deseq2 plans", check_quickstart_commands),
            ("README units.tsv executed count-matrix.py collapse", check_count_matrix_readme_units),
        ]
    )


if __name__ == "__main__":
    main()
