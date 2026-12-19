#!/usr/bin/env python3
"""Script-field quoting and argument-wiring checks with boundary stubs.

Renders the workflow's `script = "..."` templates the way the engine does
(placeholder expansion) and executes the resulting shell words against stub
`Rscript`/`python` interpreters that capture argv. This executes the shell
quoting layer without running real R/Python tools:
- deseq2_init receives the configured samples_file path and diffexp_model
  formula as exact single arguments (including spaces and single-quoted R
  strings), with empty model preserved as an empty argument;
- deseq2 receives the parallel contrast lists and contrast_exprs intact;
- pca receives its scatter variable in argv/output/log paths;
- gene2symbol/count-matrix/gtf2bed paths (including spaces) stay single args;
- mutations reverting the samples_file/model/pca-variable fixes are caught.
"""
import json
import os
import re
import tempfile

from testlib import (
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

STUB_RSCRIPT = """#!/usr/bin/env python3
import json, os, sys
log = os.environ.get("STUB_RSCRIPT_LOG")
if log:
    with open(log, "w") as fh:
        json.dump(sys.argv[1:], fh)
sys.exit(int(os.environ.get("STUB_RSCRIPT_RC", "0")))
"""
STUB_PYTHON = """#!/usr/bin/env python3
import json, os, sys
log = os.environ.get("STUB_PYTHON_LOG")
if log:
    with open(log, "w") as fh:
        json.dump(sys.argv[1:], fh)
sys.exit(int(os.environ.get("STUB_PYTHON_RC", "0")))
"""


def make_stubdir():
    d = tempfile.mkdtemp(prefix="oxo-script-stubs-")
    write_executable(os.path.join(d, "Rscript"), STUB_RSCRIPT)
    write_executable(os.path.join(d, "python"), STUB_PYTHON)
    return d


def parse_config(text):
    start = re.search(r"(?m)^\[config\]\s*$", text).start()
    end = re.search(r"(?m)^\[defaults\]\s*$", text[start:]).start() + start
    cfg = {}
    for line in text[start:end].splitlines():
        line = line.strip()
        if not line or line.startswith("#") or line.startswith("["):
            continue
        m = re.match(r'^([a-z][a-z0-9_]*)\s*=\s*"?(.*?)"?\s*$', line)
        if m:
            cfg[m.group(1)] = m.group(2)
    return cfg


def render_script(rules, rule, cfg, inputs, outputs, scatter=None, threads=1):
    script = rules[rule]["script"]
    check(script, "rule {} has no script field".format(rule))
    repl = {}
    for k, v in cfg.items():
        repl["config." + k] = str(v)
    for k, v in (scatter or {}).items():
        repl[k] = str(v)
    repl["threads"] = str(threads)
    for i, p in enumerate(inputs):
        repl["input[%d]" % i] = p
    for i, p in enumerate(outputs):
        repl["output[%d]" % i] = p
    repl["input"] = " ".join(inputs)
    repl["output"] = " ".join(outputs)
    for key in sorted(repl, key=len, reverse=True):
        script = script.replace("{" + key + "}", repl[key])
    for token in ("{config.", "{input", "{output", "{threads}", "{variable}", "{contrast}"):
        check(token not in script, "{} unexpanded placeholder {} in {!r}".format(rule, token, script))
    return script


def shape_mapping_values(cfg, **overrides):
    c = dict(cfg)
    for k, v in overrides.items():
        c[k] = "" if v is None else str(v)
    return c


def read_argv(path):
    check(os.path.exists(path), "stub interpreter was not invoked (no argv log)")
    return json.loads(read_text(path))


def check_deseq2_init(rules, cfg, stubdir):
    work = tempfile.mkdtemp(prefix="oxo-sw-desinit-")
    try:
        base_inputs = ["results/counts/all.tsv", "config/samples.tsv"]
        base_outputs = ["results/deseq2/all.rds", "results/deseq2/normcounts.tsv"]
        script = render_script(rules, "deseq2_init", cfg, base_inputs, base_outputs)
        cmd = "Rscript " + script
        log = os.path.join(work, "argv.json")
        rc, _, err = run_shell(cmd, work, {"STUB_RSCRIPT_LOG": log}, stubdir)
        check(rc == 0, "default deseq2_init render failed: " + err)
        argv = read_argv(log)
        check(len(argv) == 11, "deseq2_init expected 10 args after script, got: {}".format(argv))
        check(argv[0] == "scripts/deseq2-init.R", "script path changed: " + argv[0])
        check(argv[1] == "results/counts/all.tsv", "counts arg mismatch")
        check(argv[2] == "config/samples.tsv", "default samples arg mismatch: " + argv[2])
        check(argv[5] == cfg["diffexp_model"] == "", "default empty model arg mismatch: " + repr(argv[5]))
        check(argv[9] == "1" and argv[10] == "logs/deseq2/init.log", "threads/log args mismatch")

        # Override samples_file + model: exact single arguments.
        alt = "test/fixtures/samples_alt.tsv"
        formula = "~ jointly_handled + treatment_1 + treatment_2"
        cfg2 = shape_mapping_values(cfg, samples_file=alt, diffexp_model=formula)
        script = render_script(
            rules, "deseq2_init", cfg2,
            ["results/counts/all.tsv", alt], base_outputs,
        )
        log = os.path.join(work, "argv-alt.json")
        rc, _, err = run_shell("Rscript " + script, work, {"STUB_RSCRIPT_LOG": log}, stubdir)
        check(rc == 0, "override deseq2_init render failed: " + err)
        argv = read_argv(log)
        check(argv[2] == alt, "samples_file override not passed: " + argv[2])
        check(argv[2] != "config/samples.tsv", "samples_file still hardcoded")
        check(argv[5] == formula, "diffexp_model override not passed as one arg: " + repr(argv[5]))

        # Spaces in samples path and single quotes in formula survive quoting.
        spaced = "/tmp/oxo samples dir/samples alt.tsv"
        quoted_formula = "~ jointly_handled + factor(treatment_1, levels = c('untreated', 'treated')) + treatment_2"
        cfg3 = shape_mapping_values(cfg, samples_file=spaced, diffexp_model=quoted_formula)
        script = render_script(
            rules, "deseq2_init", cfg3,
            ["results/counts/all.tsv", spaced], base_outputs,
        )
        log = os.path.join(work, "argv-space.json")
        rc, _, err = run_shell("Rscript " + script, work, {"STUB_RSCRIPT_LOG": log}, stubdir)
        check(rc == 0, "quoted deseq2_init render failed: " + err)
        argv = read_argv(log)
        check(argv[2] == spaced, "spaced samples path split: {}".format(argv))
        check(argv[5] == quoted_formula, "quoted formula split: {}".format(argv))

        # Mutation: literal empty model ignores config override.
        _, text = parse_source_rules()
        mut_text = text.replace('\\"{config.diffexp_model}\\"', '\\"\\"', 1)
        mut_rules, _ = parse_source_rules(mut_text)
        check(
            '\\"{config.diffexp_model}\\"' not in mut_rules["deseq2_init"]["block"],
            "model mutation setup failed",
        )
        mut_script = render_script(
            mut_rules, "deseq2_init", cfg2,
            ["results/counts/all.tsv", alt], base_outputs,
        )
        log = os.path.join(work, "argv-mut.json")
        rc, _, err = run_shell("Rscript " + mut_script, work, {"STUB_RSCRIPT_LOG": log}, stubdir)
        check(rc == 0, "mutated deseq2_init render failed: " + err)
        mut_argv = read_argv(log)
        expect_neq = mut_argv[5] != formula
        check(expect_neq, "model mutation was not observable in rendered argv")

        # Mutation: hardcoded samples path in input + script.
        def check_inputs_wired(t):
            r, _ = parse_source_rules(t)
            return '"{config.samples_file}"' in r["deseq2_init"]["block"] and "config/samples.tsv" not in r["deseq2_init"]["block"]

        check(check_inputs_wired(text), "samples_file wiring check failed on clean workflow")
        mut_text2 = text.replace(
            'input = ["results/counts/all.tsv", "{config.samples_file}"]',
            'input = ["results/counts/all.tsv", "config/samples.tsv"]',
            1,
        )
        check(not check_inputs_wired(mut_text2), "samples_file mutation not observable")
    finally:
        cleanup(work)


def check_deseq2_script(rules, cfg, stubdir):
    work = tempfile.mkdtemp(prefix="oxo-sw-deseq2-")
    try:
        outputs = ["results/diffexp/treatment_1.diffexp.tsv", "results/diffexp/treatment_1.ma-plot.svg"]
        cfg_multi = shape_mapping_values(
            cfg,
            contrasts="treatment_1,treatment_2",
            contrast_variables="treatment_1,treatment_2",
            contrast_levels="treated,treated",
            contrast_exprs="c('treatment_1','treated','untreated');",
        )
        script = render_script(
            rules, "deseq2", cfg_multi, ["results/deseq2/all.rds"], outputs,
            scatter={"contrast": "treatment_2"},
        )
        log = os.path.join(work, "argv.json")
        rc, _, err = run_shell("Rscript " + script, work, {"STUB_RSCRIPT_LOG": log}, stubdir)
        check(rc == 0, "deseq2 render failed: " + err)
        argv = read_argv(log)
        check(len(argv) == 13, "deseq2 expected 12 args after script, got: {}".format(argv))
        check(argv[0] == "scripts/deseq2.R", "deseq2 script path changed")
        check(argv[4] == "treatment_1,treatment_2", "vofs arg changed: " + argv[4])
        check(argv[5] == "untreated,untreated", "base levels arg changed")
        check(argv[6] == "treatment_1,treatment_2", "contrast_variables arg changed")
        check(argv[7] == "treated,treated", "contrast_levels arg changed")
        check(argv[8] == "c('treatment_1','treated','untreated');", "contrast_exprs quoting changed: " + argv[8])
        check(argv[9] == "treatment_1,treatment_2", "contrasts arg changed")
        check(argv[10] == "treatment_2", "scatter contrast id not passed")
        check(argv[11] == "1", "threads arg changed")
        check(argv[12] == "logs/deseq2/treatment_2.diffexp.log", "log path mismatch")
    finally:
        cleanup(work)


def check_pca_script(rules, cfg, stubdir):
    work = tempfile.mkdtemp(prefix="oxo-sw-pca-")
    try:
        for variable in ("treatment_1", "jointly_handled"):
            out = "results/pca.%s.svg" % variable
            script = render_script(
                rules, "pca", cfg, ["results/deseq2/all.rds"], [out],
                scatter={"variable": variable},
            )
            log = os.path.join(work, variable + ".json")
            rc, _, err = run_shell("Rscript " + script, work, {"STUB_RSCRIPT_LOG": log}, stubdir)
            check(rc == 0, "pca render failed for {}: {}".format(variable, err))
            argv = read_argv(log)
            check(argv == [
                "scripts/plot-pca.R",
                "results/deseq2/all.rds",
                out,
                variable,
                "logs/pca.%s.log" % variable,
            ], "pca argv mismatch for {}: {}".format(variable, argv))
    finally:
        cleanup(work)


def check_gene2symbol_and_python_scripts(rules, cfg, stubdir):
    work = tempfile.mkdtemp(prefix="oxo-sw-other-")
    try:
        map_path = "/tmp/oxo map dir/gene symbol map.tsv"
        cfg2 = shape_mapping_values(cfg, biomart_species="mmusculus", gene_symbol_map=map_path)
        script = render_script(
            rules, "gene_2_symbol_counts", cfg2,
            ["results/counts/all.tsv"], ["results/counts/all.symbol.tsv"],
        )
        log = os.path.join(work, "g2s.json")
        rc, _, err = run_shell("Rscript " + script, work, {"STUB_RSCRIPT_LOG": log}, stubdir)
        check(rc == 0, "gene2symbol render failed: " + err)
        argv = read_argv(log)
        check(argv[3] == "mmusculus", "biomart species arg mismatch: {}".format(argv))
        check(argv[5] == map_path, "gene_symbol_map path split: {}".format(argv))

        # count-matrix units_file path with spaces stays one arg.
        cfg3 = shape_mapping_values(cfg, units_file="/tmp/oxo units dir/units alt.tsv")
        script = render_script(
            rules, "count_matrix", cfg3,
            ["results/star/A-lane1/ReadsPerGene.out.tab", "results/star/B-lane1/ReadsPerGene.out.tab"],
            ["results/counts/all.tsv"],
        )
        log = os.path.join(work, "cm.json")
        rc, _, err = run_shell("python " + script, work, {"STUB_PYTHON_LOG": log}, stubdir)
        check(rc == 0, "count_matrix render failed: " + err)
        argv = read_argv(log)
        check(argv[1] == "/tmp/oxo units dir/units alt.tsv", "units_file not one quoted arg: {}".format(argv))
        check(argv[2] == "results/counts/all.tsv", "count_matrix output arg mismatch")
        check(argv[3:5] == [
            "results/star/A-lane1/ReadsPerGene.out.tab",
            "results/star/B-lane1/ReadsPerGene.out.tab",
        ], "count_matrix input list mismatch: {}".format(argv))
        check(argv[5] == "logs/count-matrix.log", "count_matrix log arg mismatch")

        script = render_script(
            rules, "rseqc_gtf2bed", cfg,
            ["resources/genome.gtf"], ["results/qc/rseqc/annotation.bed", "results/qc/rseqc/annotation.db"],
        )
        log = os.path.join(work, "gtf2bed.json")
        rc, _, err = run_shell("python " + script, work, {"STUB_PYTHON_LOG": log}, stubdir)
        check(rc == 0, "gtf2bed render failed: " + err)
        argv = read_argv(log)
        check(argv == [
            "scripts/gtf2bed.py",
            "resources/genome.gtf",
            "results/qc/rseqc/annotation.bed",
            "results/qc/rseqc/annotation.db",
        ], "gtf2bed argv mismatch: {}".format(argv))
    finally:
        cleanup(work)


SCRIPT_PLACEHOLDER_RE = re.compile(
    r"(\{config\.[^}]+\}|\{input\[[0-9]+\]\}|\{output\[[0-9]+\]\}|\{variable\}|\{contrast\})"
)


def _scan_shell(text):
    """Lex a shell string into (double_quoted_spans, comment_spans).

    Handles backslash escapes (including escaped quotes), single-quoted
    regions, nested $(...) command substitutions with their own quotes, and
    word-initial # comments. This is a lexical approximation for static
    placeholder checks, not a full shell parser.
    """
    n = len(text)
    double_spans = []
    comment_spans = []
    word_start = " \t\n;|&()<>"

    def skip_single(i):
        j = text.find("'", i + 1)
        return n if j == -1 else j + 1

    def skip_comment(i):
        j = text.find("\n", i)
        end = n if j == -1 else j
        comment_spans.append((i, end))
        return end

    def skip_cmd_subst(i):
        depth = 1
        while i < n and depth > 0:
            c = text[i]
            if c == "\\":
                i += 2
                continue
            if c == "'":
                i = skip_single(i)
                continue
            if c == '"':
                i = skip_double(i)
                continue
            if c == "#" and (i == 0 or text[i - 1] in word_start):
                i = skip_comment(i)
                continue
            if c == "(":
                depth += 1
            elif c == ")":
                depth -= 1
            i += 1
        return i

    def skip_double(i):
        start = i
        i += 1
        while i < n:
            c = text[i]
            if c == "\\":
                i += 2
                continue
            if c == '"':
                double_spans.append((start, i + 1))
                return i + 1
            if c == "$" and i + 1 < n and text[i + 1] == "(":
                i = skip_cmd_subst(i + 2)
                continue
            i += 1
        return n

    i = 0
    while i < n:
        c = text[i]
        if c == "\\":
            i += 2
            continue
        if c == "'":
            i = skip_single(i)
            continue
        if c == '"':
            i = skip_double(i)
            continue
        if c == "#" and (i == 0 or text[i - 1] in word_start):
            i = skip_comment(i)
            continue
        i += 1
    return double_spans, comment_spans


def double_quoted_spans(text):
    """Return approximate double-quoted spans in a shell string."""
    return _scan_shell(text)[0]


def _in_span(pos, spans):
    return any(a <= pos < b for a, b in spans)


def _inside_span(start, end, spans):
    return any(a < start and end <= b for a, b in spans)


def unquoted_script_placeholders(rules):
    unquoted = []
    for name, rule in sorted(rules.items()):
        script = rule["script"]
        if not script:
            continue
        spans, comments = _scan_shell(script)
        for m in SCRIPT_PLACEHOLDER_RE.finditer(script):
            if _in_span(m.start(), comments):
                continue
            if not _inside_span(m.start(), m.end(), spans):
                unquoted.append((name, m.group(0)))
        # count_matrix's {input} list is intentionally space-joined; no raw
        # non-comment {input} placeholder may survive in the other scripts.
        if name != "count_matrix":
            for m in re.finditer(r"\{input\}", script):
                if not _in_span(m.start(), comments):
                    unquoted.append((name, "{input}"))
                    break
    return unquoted


def check_script_quoting_static(rules):
    # Scanner self-tests: comment placeholders are ignored; escaped quotes
    # must not flip quote parity; genuine unquoted placeholders still flag.
    good = {
        "comments": {"script": 'script.R "{input[0]}" # {config.comment}'},
        "escaped_quote_ok": {"script": 'script.R "say \\"hi\\"" "{input[0]}"'},
        "escaped_quote_inside": {"script": 'script.R "say \\"hi {input[0]}\\""'},
        "comment_input": {"script": "echo ok # {input}"},
        "count_matrix": {"script": "python count-matrix.py {input}"},
    }
    check(
        not unquoted_script_placeholders(good),
        "script quoting self-test false positive: {}".format(
            unquoted_script_placeholders(good)
        ),
    )
    bad_escaped = {"r": {"script": 'script.R "say \\"hi"; {input[0]}'}}
    check(
        ("r", "{input[0]}") in unquoted_script_placeholders(bad_escaped),
        "escaped-quote script placeholder was missed",
    )
    bad_plain = {"r": {"script": "script.R {input[0]}"}}
    check(
        ("r", "{input[0]}") in unquoted_script_placeholders(bad_plain),
        "unquoted script placeholder was missed",
    )
    bad_input = {"r": {"script": "python x.py {input}"}}
    check(
        ("r", "{input}") in unquoted_script_placeholders(bad_input),
        "raw {{input}} placeholder in non-count_matrix script was missed",
    )
    unquoted = unquoted_script_placeholders(rules)
    check(not unquoted, "unquoted script placeholders: {}".format(unquoted))


def unquoted_shell_placeholders(rules):
    """Every single-valued placeholder is double-quoted; multi/flag-list
    expansions are explicit, documented allowlist exceptions."""
    pat = re.compile(
        r"\{(config\.[A-Za-z0-9_]+|input\[[0-9]+\]|input|output\[[0-9]+\]|"
        r"meta\.[A-Za-z0-9_]+|sample|variable|contrast|threads|"
        r"effective_threads|effective_memory_mb)\}"
    )
    numeric = {"{threads}", "{effective_threads}", "{effective_memory_mb}"}
    flag_lists = {"{config.star_index_extra}", "{config.star_align_extra}"}
    allowed_input_lists = {("multiqc", "{input}")}
    unquoted = []
    for name, rule in sorted(rules.items()):
        sh = rule["shell"]
        if not sh:
            continue
        spans, comments = _scan_shell(sh)
        for m in pat.finditer(sh):
            tok = m.group(0)
            if _in_span(m.start(), comments):
                continue
            if _inside_span(m.start(), m.end(), spans):
                continue
            if tok in numeric or tok in flag_lists:
                continue
            if (name, tok) in allowed_input_lists:
                continue
            unquoted.append((name, tok))
    return unquoted


def check_shell_quoting_static(rules):
    # Scanner self-tests: comment placeholders ignored; escaped quotes do not
    # desynchronise quoting; unquoted placeholders still flag.
    good = {
        "comments": {"shell": 'echo ok # {config.comment}\n'},
        "escaped_quote_ok": {"shell": 'echo "say \\"hi\\"" "{config.x}"\n'},
        "escaped_quote_inside": {"shell": 'echo "say \\"hi {config.x}\\""\n'},
    }
    check(
        not unquoted_shell_placeholders(good),
        "shell quoting self-test false positive: {}".format(
            unquoted_shell_placeholders(good)
        ),
    )
    bad_escaped = {"r": {"shell": 'echo "say \\"hi"; {config.x}\n'}}
    check(
        ("r", "{config.x}") in unquoted_shell_placeholders(bad_escaped),
        "escaped-quote shell placeholder was missed",
    )
    unquoted = unquoted_shell_placeholders(rules)
    check(not unquoted, "unquoted shell placeholders: {}".format(unquoted))

    # Mutation: removing the quotes on star_index inputs must be caught.
    mut_rules = {k: dict(v) for k, v in rules.items()}
    mut_rules["star_index"]["shell"] = mut_rules["star_index"]["shell"].replace(
        '--genomeFastaFiles "{input[0]}" --sjdbGTFfile "{input[1]}"',
        "--genomeFastaFiles {input[0]} --sjdbGTFfile {input[1]}",
        1,
    )
    check(
        mut_rules["star_index"]["shell"] != rules["star_index"]["shell"],
        "shell quoting mutation setup failed",
    )
    if not unquoted_shell_placeholders(mut_rules):
        raise CheckFailure("unquoted star_index input mutation was not caught")


def main():
    _, text = parse_source_rules()
    cfg = parse_config(text)
    rules, _ = parse_source_rules(text)
    stubdir = make_stubdir()
    try:
        run_python_checks(
            [
                ("script fields quote all placeholder arguments", lambda: check_script_quoting_static(rules)),
                ("shell single-value placeholders quoted (documented list exceptions)", lambda: check_shell_quoting_static(rules)),
                ("deseq2_init samples_file/model argv", lambda: check_deseq2_init(rules, cfg, stubdir)),
                ("deseq2 parallel contrast argv", lambda: check_deseq2_script(rules, cfg, stubdir)),
                ("pca scatter variable argv", lambda: check_pca_script(rules, cfg, stubdir)),
                ("gene2symbol/count-matrix/gtf2bed argv quoting", lambda: check_gene2symbol_and_python_scripts(rules, cfg, stubdir)),
            ]
        )
    finally:
        cleanup(stubdir)


if __name__ == "__main__":
    main()
