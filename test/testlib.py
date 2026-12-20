#!/usr/bin/env python3
"""Shared helpers for the offline acceptance checks (stdlib only)."""
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


class CheckFailure(Exception):
    pass


def fail(msg):
    raise CheckFailure(msg)


def check(cond, msg):
    if not cond:
        fail(msg)


def read_text(path):
    with open(path, "r", encoding="utf-8") as fh:
        return fh.read()


def write_executable(path, body):
    with open(path, "w", encoding="utf-8") as fh:
        fh.write(body)
    os.chmod(path, 0o755)


def run_shell(shell, cwd, extra_env=None, stubdir=None):
    env = os.environ.copy()
    if stubdir:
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


def oxo_bin():
    return os.environ.get("OXO", "oxo-flow")


def run_oxo(args, cwd=ROOT, env=None):
    e = os.environ.copy()
    if env:
        e.update(env)
    return subprocess.run(
        [oxo_bin()] + list(args),
        cwd=cwd,
        env=e,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        universal_newlines=True,
    )


def dry_run_json(config_args=None, samples="first:1", workflow=None, cwd=ROOT,
                 profile=None):
    wf = workflow or "main.oxoflow"
    args = ["dry-run", wf, "--json"]
    if samples:
        args += ["--samples", samples]
    if profile:
        args += ["--profile", profile]
    for key, value in (config_args or {}).items():
        args += ["--arg", "{}={}".format(key, value)]
    p = run_oxo(args, cwd=cwd)
    if p.returncode != 0:
        fail("dry-run failed: " + p.stderr[-1000:])
    return json.loads(p.stdout)


def plan_by_name(plan):
    return {p["name"]: p for p in plan}


def parse_source_rules(text=None):
    if text is None:
        text = read_text(os.path.join(ROOT, "main.oxoflow"))
    rules = {}
    for block in re.split(r"(?m)^\[\[rules\]\]\s*$", text)[1:]:
        m = re.search(r'(?m)^name = "([^"]+)"', block)
        if not m:
            continue
        name = m.group(1)
        sm = re.search(r'(?ms)^shell = """\n(.*?)\n"""', block)
        sc = re.search(r'(?m)^script = "(.*)"\s*$', block)
        env = re.search(r'(?m)^conda = "([^"]+)"', block)
        scatter = re.search(r'(?m)^scatter = \{([^}]*)\}', block)
        when = re.search(r'(?m)^when = "([^"]*)"', block)
        script_text = ""
        if sc:
            script_text = json.loads('"' + sc.group(1) + '"')
        rules[name] = {
            "name": name,
            "block": block,
            "shell": sm.group(1) if sm else "",
            "script": script_text,
            "raw_script": sc.group(1) if sc else "",
            "env": env.group(1) if env else "",
            "scatter": scatter.group(1) if scatter else "",
            "when": when.group(1) if when else "",
        }
    return rules, text


def parse_env_yaml(path):
    channels = []
    deps = []
    section = None
    for raw in read_text(path).splitlines():
        line = raw.strip()
        if not line or line.startswith("#"):
            continue
        if line == "channels:":
            section = "channels"
            continue
        if line == "dependencies:":
            section = "deps"
            continue
        if line.startswith("-"):
            item = line[1:].strip()
            if section == "channels":
                channels.append(item)
            elif section == "deps":
                deps.append(item)
    return channels, deps


def make_tempdir(prefix="oxo-check-"):
    return tempfile.mkdtemp(prefix=prefix)


def cleanup(path):
    shutil.rmtree(path, ignore_errors=True)


def run_python_checks(checks):
    """Run a list of (name, callable) checks, print PASS/FAIL."""
    for name, fn in checks:
        try:
            fn()
        except CheckFailure as exc:
            print("FAIL: [{}] {}".format(name, exc), file=sys.stderr)
            sys.exit(1)
        except Exception as exc:  # noqa: BLE001 - report unexpected failures clearly
            print("FAIL: [{}] unexpected {}: {}".format(name, type(exc).__name__, exc), file=sys.stderr)
            sys.exit(1)
        print("ok: " + name)
    print("PASS")
