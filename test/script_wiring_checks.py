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
- mutations reverting the samples_file/model fixes are caught; static quoting
  self-tests cover comment, escape, single-quote and nested $() regressions.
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


def _lex_shell(text):
    """Lex shell text into (double_spans, single_spans, comment_spans).

    Spans are (start, end) offsets into text. Outer double quotes do NOT
    cover a command substitution interior: `$(...)` is lexed as its own
    shell context because word-splitting applies inside `"$(...)"`; inner
    double/single-quoted spans start inside the substitution, and the outer
    double-quoted span resumes after the matching `)`. Single-quoted regions
    skip embedded double quotes. `#` starts a comment only at a shell word
    boundary, so `)#` after a command substitution is literal word text, not
    a comment (matching shell grammar). This is a lexical approximation for
    static placeholder checks, not a full shell parser.
    """
    n = len(text)
    double_spans = []
    single_spans = []
    comment_spans = []

    def lex_fragment(i, stop_on_rparen=False):
        at_word_start = True
        paren_depth = 0
        while i < n:
            c = text[i]
            if c in " \t\n":
                at_word_start = True
                i += 1
                continue
            if c == "\\":
                i += 2
                at_word_start = False
                continue
            if c == "'":
                j = text.find("'", i + 1)
                if j == -1:
                    single_spans.append((i, n))
                    i = n
                else:
                    single_spans.append((i, j + 1))
                    i = j + 1
                at_word_start = False
                continue
            if c == '"':
                i = scan_double(i)
                at_word_start = False
                continue
            if c == "$" and i + 1 < n and text[i + 1] == "(":
                i = lex_fragment(i + 2, stop_on_rparen=True)
                # After an expansion the next character continues the same
                # word; `$(cmd)#text` has a literal `#`, not a comment.
                at_word_start = False
                continue
            if c == "#" and at_word_start:
                j = text.find("\n", i)
                end = n if j == -1 else j
                comment_spans.append((i, end))
                i = end
                continue
            if stop_on_rparen:
                if c == "(":
                    paren_depth += 1
                    at_word_start = True
                    i += 1
                    continue
                if c == ")":
                    if paren_depth == 0:
                        return i + 1
                    paren_depth -= 1
                    at_word_start = True
                    i += 1
                    continue
            if c in ";|&<>()":
                at_word_start = True
            else:
                at_word_start = False
            i += 1
        return i

    def scan_double(i):
        seg_start = i
        i += 1
        while i < n:
            c = text[i]
            if c == "\\":
                i += 2
                continue
            if c == '"':
                close = i + 1
                if seg_start < close:
                    double_spans.append((seg_start, close))
                return close
            if c == "$" and i + 1 < n and text[i + 1] == "(":
                # Close the outer segment before the substitution; the
                # interior is lexed as its own shell context and the outer
                # double-quoted segment resumes anchored at the closing ')'.
                if seg_start < i:
                    double_spans.append((seg_start, i))
                i = lex_fragment(i + 2, stop_on_rparen=True)
                seg_start = i - 1 if i > 0 else i
                continue
            i += 1
        if seg_start < n:
            double_spans.append((seg_start, n))
        return n

    lex_fragment(0)
    return double_spans, single_spans, comment_spans


def _scan_shell(text):
    """Return (double_quoted_spans, comment_spans) for a shell string."""
    double_spans, _single_spans, comment_spans = _lex_shell(text)
    return double_spans, comment_spans


def double_quoted_spans(text):
    """Return approximate double-quoted spans in a shell string."""
    return _scan_shell(text)[0]


def _quoted_spans(text):
    """Return quoted spans (double + single) and comment spans."""
    double_spans, single_spans, comment_spans = _lex_shell(text)
    return double_spans + single_spans, comment_spans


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
        spans, comments = _quoted_spans(script)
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
    # Scanner self-tests (reverting inner-$() handling, single-quote skipping
    # or comment awareness fails these): comment placeholders ignored, escaped
    # quotes don't flip parity, `"$(...)"` interiors are lexed independently,
    # single-quoted regions (including embedded double quotes) are safe.
    good = {
        "comments": {"script": 'script.R "{input[0]}" # {config.comment}'},
        "escaped_quote_ok": {"script": 'script.R "say \\"hi\\"" "{input[0]}"'},
        "escaped_quote_inside": {"script": 'script.R "say \\"hi {input[0]}\\""'},
        "cmd_subst_quoted": {"script": 'script.R "$(dirname "{input[0]}")"'},
        "cmd_subst_nested_quoted": {
            "script": 'script.R "$(echo $(echo "{input[0]}"))"'
        },
        "single_quoted": {"script": "script.R '{input[0]}'"},
        "single_quote_embedded_double": {
            "script": "script.R 'a\"b' \"{input[0]}\""
        },
        "comment_after_cmd_subst": {
            "script": 'script.R "$(echo hi)" # {config.comment}'
        },
        "comment_input": {"script": "echo ok # {input}"},
        "count_matrix": {"script": "python count-matrix.py {input}"},
    }
    check(
        not unquoted_script_placeholders(good),
        "script quoting self-test false positive: {}".format(
            unquoted_script_placeholders(good)
        ),
    )
    bad_script_cases = [
        ("escaped-quote", 'script.R "say \\"hi"; {input[0]}', "{input[0]}"),
        ("plain", "script.R {input[0]}", "{input[0]}"),
        ("cmd-subst-unquoted", 'script.R "$(dirname {input[0]})"', "{input[0]}"),
        (
            "nested-cmd-subst-unquoted",
            'script.R "$(echo $(echo {input[0]}))"',
            "{input[0]}",
        ),
        (
            "single-quote-embedded-double",
            "script.R 'a\"b' {input[0]} \"z\"",
            "{input[0]}",
        ),
        (
            "hash-after-cmd-subst",
            "script.R $(echo hi)# {input[0]}",
            "{input[0]}",
        ),
        ("raw-input-list", "python x.py {input}", "{input}"),
    ]
    for label, script, tok in bad_script_cases:
        got = unquoted_script_placeholders({"r": {"script": script}})
        check(
            ("r", tok) in got,
            "script quoting self-test missed {}: {}".format(label, got),
        )
    unquoted = unquoted_script_placeholders(rules)
    check(not unquoted, "unquoted script placeholders: {}".format(unquoted))


def unquoted_shell_placeholders(rules):
    """Every single-valued placeholder is quoted (double quotes preferred;
    single-quoted literal spans are accepted); multi/flag-list expansions are
    explicit, documented allowlist exceptions."""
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
        spans, comments = _quoted_spans(sh)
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
    # desynchronise quoting; outer double quotes do not cover `$(...)`
    # interiors; single quotes skip embedded double quotes; unquoted
    # placeholders inside command substitutions still flag.
    good = {
        "comments": {"shell": 'echo ok # {config.comment}\n'},
        "escaped_quote_ok": {"shell": 'echo "say \\"hi\\"" "{config.x}"\n'},
        "escaped_quote_inside": {"shell": 'echo "say \\"hi {config.x}\\""\n'},
        "single_quoted_ok": {"shell": "echo '{config.x}'\n"},
        "single_quote_embedded_double": {
            "shell": "echo 'a\"b' \"{config.x}\"\n"
        },
        "cmd_subst_double_quoted": {
            "shell": 'echo "$(dirname "{config.x}")"\n'
        },
        "cmd_subst_single_quoted": {
            "shell": "echo \"$(dirname '{config.x}')\"\n"
        },
        "cmd_subst_outside_quoted": {
            "shell": 'echo "$(dirname x) {config.x}"\n'
        },
        "nested_cmd_subst_quoted": {
            "shell": 'echo "$(echo $(echo "{config.x}"))"\n'
        },
        "comment_after_cmd_subst": {"shell": "echo $(echo hi) # {config.x}\n"},
    }
    check(
        not unquoted_shell_placeholders(good),
        "shell quoting self-test false positive: {}".format(
            unquoted_shell_placeholders(good)
        ),
    )
    # Explicit span regression: a command-substitution interior must not be
    # covered by the surrounding double quote, while suffix text still is.
    probe = 'echo "$(echo inner) outer"\n'
    dspans, _cspans = _scan_shell(probe)
    check(
        not _inside_span(probe.index("inner"), probe.index("inner") + 5, dspans),
        "outer double quote span wrongly covers $() interior: {}".format(dspans),
    )
    check(
        _inside_span(probe.index("outer"), probe.index("outer") + 5, dspans),
        "outer double quote span lost text after $(): {}".format(dspans),
    )
    bad_shell_cases = [
        ("escaped-quote", 'echo "say \\"hi"; {config.x}\n', "{config.x}"),
        ("cmd-subst-unquoted", 'echo "$(echo {config.x})"\n', "{config.x}"),
        ("cmd-subst-dirname-unquoted", 'echo "$(dirname {config.x})"\n', "{config.x}"),
        (
            "get-sra-inner-quotes-removed",
            'echo "$(head -c 1 $tmp/{meta.sra}_1.fastq)"\n',
            "{meta.sra}",
        ),
        (
            "nested-cmd-subst-unquoted",
            'echo "$(echo $(echo {config.x}))"\n',
            "{config.x}",
        ),
        (
            "single-quote-embedded-double",
            "echo 'a\"b' {config.x} \"z\"\n",
            "{config.x}",
        ),
        ("hash-after-cmd-subst", "echo $(echo hi)# {config.x}\n", "{config.x}"),
    ]
    for label, shell, tok in bad_shell_cases:
        got = unquoted_shell_placeholders({"r": {"shell": shell}})
        check(
            ("r", tok) in got,
            "shell quoting self-test missed {}: {}".format(label, got),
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


SCANNER_MUTATIONS = [
    (
        "inner-$() handling reverted",
        """            if c == "$" and i + 1 < n and text[i + 1] == "(":
                # Close the outer segment before the substitution; the
                # interior is lexed as its own shell context and the outer
                # double-quoted segment resumes anchored at the closing ')'.
                if seg_start < i:
                    double_spans.append((seg_start, i))
                i = lex_fragment(i + 2, stop_on_rparen=True)
                seg_start = i - 1 if i > 0 else i
                continue
""",
        """            if False:
                pass
""",
    ),
    (
        "single-quote skipping reverted",
        """            if c == "'":
                j = text.find("'", i + 1)
                if j == -1:
                    single_spans.append((i, n))
                    i = n
                else:
                    single_spans.append((i, j + 1))
                    i = j + 1
                at_word_start = False
                continue
""",
        """            if c == "'":
                i += 1
                at_word_start = False
                continue
""",
    ),
]


def check_scanner_mutation_reverts():
    """Mutation self-tests for the quoting lexer.

    Re-generate this module with inner-$() handling or single-quote skipping
    reverted and assert check_shell_quoting_static's self-tests fail.
    """
    src_path = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                            "script_wiring_checks.py")
    src = read_text(src_path)
    probe_rules = {
        "star_index": {
            "shell": 'cmd --genomeFastaFiles "{input[0]}" --sjdbGTFfile "{input[1]}"\n'
        }
    }
    for label, old, new in SCANNER_MUTATIONS:
        mut_src = src.replace(old, new, 1)
        check(mut_src != src, "scanner mutation setup failed: " + label)
        ns = {
            "__name__": "mutated_script_wiring_checks",
            "__file__": src_path,
        }
        exec(compile(mut_src, "<mutated-script-wiring-checks>", "exec"), ns)
        try:
            ns["check_shell_quoting_static"](probe_rules)
        except CheckFailure:
            continue
        raise CheckFailure("scanner mutation not caught: " + label)


def check_shell_quoting_and_lexer_mutations(rules):
    check_shell_quoting_static(rules)
    check_scanner_mutation_reverts()


def main():
    _, text = parse_source_rules()
    cfg = parse_config(text)
    rules, _ = parse_source_rules(text)
    stubdir = make_stubdir()
    try:
        run_python_checks(
            [
                ("script fields quote all placeholder arguments", lambda: check_script_quoting_static(rules)),
                ("shell single-value placeholders quoted (documented list exceptions)", lambda: check_shell_quoting_and_lexer_mutations(rules)),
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
