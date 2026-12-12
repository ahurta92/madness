#!/usr/bin/env python3
"""Run one quantum-chemistry example deck and check it against its reference.

A qctest case is a self-contained directory (see src/examples/qc/README.md):

    <case>/<case>.in                        the input deck
    <case>/run.sh                           one-liner invocation
    <case>/check.json                       result keys + tolerances
        (each check: "key" plus "tol" | "rtol" | "max" | "min"; see compare();
        optional "file": "results" | "calc_info" names the file the key is
        read from, see FILES; a key may select a list item by field value,
        see lookup(); "count": true compares the length of a list),
        or "expect_error": "<text>" for a case that must be REFUSED
        (see check_expected_error(); no checks and no reference needed;
        a top-level "file": "results" reads the failure from results.json);
        optional "expect_files": [glob, ...] relative to the work dir, each of
        which must match a produced file (see check_expected_files())
    <case>/reference/<case>.results.json    compared numerically (checks on results)
    <case>/reference/<case>.calc_info.json  compared numerically (checks on calc_info)
    <case>/reference/<case>.out             for humans; never compared
A refusal case with "file": "input" expects the deck to be refused while it is
read: non-zero exit, the message in the run log, and no results.json.
A top-level "expect_exit": "nonzero" is for a run that must fail after writing
its results (for example a response stopped at its iteration limit): the checks
run as usual, and the case passes only if madqc also exited non-zero. A case
whose checks all use "equals", "min" or "max" needs no reference file.

A ground-state or response run (madqc --wf=scf / --optimize --wf=scf /
--wf=response) writes results.json and no calc_info.json, so its case has no
calc_info reference and its checks read results. calc_info.json is written, and
read, only for the other applications (nemo, cis, cc2, mp2, oep, and
--optimize --wf=nemo). A case needs the
files its checks name, and no other.

The case is copied into the current working directory and run there, so the
source tree is never written to.  ctest supplies a per-case scratch directory;
for a manual run, cd into an empty directory first.  That directory is emptied
before every run -- madqc restarts from its own leftover orbitals otherwise.

    bin/run_qctest.py --case src/examples/qc/scf_h2o_hf
    bin/run_qctest.py --case src/examples/qc/scf_h2o_hf --update   # regenerate reference

Exit codes: 0 pass, 1 fail, 77 skipped (ctest's SKIP_RETURN_CODE).
"""

import argparse
import fnmatch
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

SKIP = 77

# The files a check can read. A check names one with "file"; without it, it
# reads calc_info.json. Each maps to (the run's file, the reference's name).
FILES = ("calc_info", "results")
DEFAULT_FILE = "calc_info"

# Everything a check entry may carry.
ENTRY_FIELDS = {"key", "file", "count", "tol", "rtol", "max", "min", "allow_zero", "equals"}


def output_files(case, workdir, check):
    """file kind -> (path of the run's file, path of its reference)."""
    # madqc names its output after the deck: <case>.in -> the run folder
    # <case>/, which holds results.json, and, for the applications without a
    # results.json entry, <case>.calc_info.json.
    # (A deck literally named `input` would fall back to the default prefix `mad`,
    # which is why cases name the deck after themselves.)
    calc_info = workdir / check.get("output", f"{case.name}.calc_info.json")
    return {"calc_info": (calc_info, case / "reference" / calc_info.name),
            "results": (workdir / case.name / "results.json",
                        case / "reference" / f"{case.name}.results.json")}


def file_kinds(checks):
    """The file kinds the checks read, in FILES order."""
    named = {entry.get("file", DEFAULT_FILE) for entry in checks}
    return [kind for kind in FILES if kind in named]


def load_check(case, updating):
    """Read check.json, failing loudly rather than with a KeyError deep in the run.

    Under --update the checks are not needed yet: generating the reference first
    and then reading it to decide what is worth comparing is the natural order
    when adding a case.
    """
    check_file = case / "check.json"
    if not check_file.is_file():
        if updating:
            print(f"note: no check.json in {case} yet")
            return {}
        sys.exit(f"qctest: no check.json in {case}")
    with open(check_file) as f:
        check = json.load(f)
    if not check.get("checks") and not check.get("expect_error") and not updating:
        sys.exit(f"qctest: {check_file} lists no checks")
    return check


def should_skip(requires):
    """Resource gates, mirroring test_utilities.skip_on_small_machines but declarative.

    The thread gate reads MAD_NUM_THREADS when it is set and otherwise falls back
    to the detected core count. `skip_on_small_machines` looks at the env var
    alone, so it reports "too small" on any machine that has not exported it --
    which is why those tests skip nearly everywhere.
    """
    min_threads = requires.get("threads")
    if min_threads is not None:
        env = os.environ.get("MAD_NUM_THREADS")
        threads = int(env) if env else (os.cpu_count() or 1)
        if threads < min_threads:
            return (f"needs {min_threads} threads, found {threads} "
                    f"({'MAD_NUM_THREADS' if env else 'detected cores'})")

    if requires.get("mpi"):
        mpiexec = os.environ.get("MPIEXEC", "mpiexec")
        if shutil.which(mpiexec) is None:
            return f"needs MPI, but '{mpiexec}' is not on PATH"

    for var in requires.get("env", []):
        if not os.environ.get(var):
            return f"needs environment variable {var}"

    return None


MARKER = ".qctest_workdir"


def clean_workdir(case, workdir, force=False):
    """Empty the working directory before staging.

    madqc leaves saved states behind under <case>/states/
    and restarts from them on the next run. A repeated qctest then
    converges onto the *previous* run's orbitals instead of solving the deck, which
    makes the case pass or fail according to what ran there last. That has already
    masked a real regression, so every run starts from an empty directory.

    Wiping a directory is destructive, so do it only where we can tell the directory
    is ours: it is empty, it carries our marker, or it holds this case's own output
    from an earlier run (which covers scratch dirs created before the marker existed).
    Anything else is a directory we do not recognise -- most likely a manual run
    started in the wrong place -- and we refuse rather than delete. --clean overrides.
    """
    if case == workdir:
        sys.exit(f"qctest: refusing to run inside the case directory {case}; "
                 "cd into an empty scratch directory first")

    entries = sorted(workdir.iterdir())
    if not entries:
        (workdir / MARKER).write_text(f"{case.name}\n")
        return

    ours = {MARKER, case.name, f"{case.name}.calc_info.json",
            f"{case.name}.out", f"{case.name}.run.log"}
    if not force and not any(e.name in ours for e in entries):
        sys.exit(f"qctest: {workdir} is not empty and holds no output of case "
                 f"'{case.name}', so it does not look like a scratch directory:\n"
                 + "\n".join(f"    {e.name}" for e in entries[:10])
                 + f"\nRun from an empty directory, or pass --clean to erase this one.")

    for entry in entries:
        if entry.is_dir() and not entry.is_symlink():
            shutil.rmtree(entry)
        else:
            entry.unlink()
    (workdir / MARKER).write_text(f"{case.name}\n")


def stage(case, workdir):
    """Copy the case into workdir, skipping the reference (which must stay read-only)."""
    for entry in sorted(case.iterdir()):
        if entry.name in ("reference", "check.json", "README.md"):
            continue
        if entry.is_dir():
            shutil.copytree(entry, workdir / entry.name, dirs_exist_ok=True)
        else:
            shutil.copy2(entry, workdir / entry.name)
    return workdir / "run.sh"


def run(runscript, logfile):
    """Execute run.sh through sh, so the checked-in one-liner is what gets tested.

    Output is streamed line by line to our stdout AND to logfile as it arrives,
    rather than captured and printed at exit. A correlated case can run for tens
    of minutes; buffering its output until the end leaves no way to tell a slow
    run from a wedged one except stack samples and file mtimes.
    """
    cmd = ["sh", str(runscript.name)]
    print("executing:", " ".join(cmd), "  (MADQC=%s)" % os.environ.get("MADQC", "madqc"))
    print("streaming output to:", logfile)
    sys.stdout.flush()

    with open(logfile, "w", buffering=1) as log:
        p = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                             encoding="utf-8", errors="replace", bufsize=1)
        for line in p.stdout:
            sys.stdout.write(line)
            sys.stdout.flush()
            log.write(line)
        p.wait()

    print("program exit code:", p.returncode)
    return p.returncode


class SelectorError(LookupError):
    """A key-path selector that matched no list item, or more than one."""


SELECTOR_TOL = 1e-9


def _matches(item, selector):
    """Whether a list item has every field of the selector, numbers within SELECTOR_TOL."""
    if not isinstance(item, dict):
        return False
    for field, want in selector.items():
        if field not in item:
            return False
        have = item[field]
        if _number(want) and _number(have):
            if abs(have - want) > SELECTOR_TOL:
                return False
        elif have != want or type(have) is not type(want):
            return False
    return True


def is_wildcard(k):
    """A key path element {"match": "<pattern>"}: every key of an object that
    matches the shell-style pattern (fnmatch, case-sensitive)."""
    return isinstance(k, dict) and list(k) == ["match"] and isinstance(k["match"], str)


def has_wildcard(entry):
    return any(is_wildcard(k) for k in entry["key"])


def lookup(data, keys):
    """Walk a key path: a string indexes an object, an int a list, and an object
    such as {"frequency": 0.05} selects the one list item whose fields equal it
    (numbers within SELECTOR_TOL). A selector that matches no item or more than
    one raises SelectorError. A wildcard ({"match": ...}) selects several values
    and is walked by expand(), not here."""
    for k in keys:
        if is_wildcard(k):
            raise SelectorError(f"wildcard {json.dumps(k)} selects several values; "
                                "it is only valid in a check with 'max' or 'min'")
        if isinstance(k, dict):
            if not isinstance(data, list):
                raise TypeError(f"selector {json.dumps(k)} applied to a {type(data).__name__}, not a list")
            hits = [item for item in data if _matches(item, k)]
            if len(hits) != 1:
                raise SelectorError(f"selector {json.dumps(k)} matched {len(hits)} of "
                                    f"{len(data)} items; it must match exactly one")
            data = hits[0]
        else:
            data = data[k]
    return data


def expand(data, keys):
    """Every (concrete key path, value) a key path with wildcards selects, in
    key order. A wildcard that selects nothing raises SelectorError."""
    for i, k in enumerate(keys):
        if is_wildcard(k):
            node = lookup(data, keys[:i])
            if not isinstance(node, dict):
                raise TypeError(f"wildcard {json.dumps(k)} applied to a {type(node).__name__}, not an object")
            names = sorted(name for name in node if fnmatch.fnmatchcase(name, k["match"]))
            if not names:
                raise SelectorError(f"wildcard {json.dumps(k)} matched none of the {len(node)} keys")
            found = []
            for name in names:
                found += expand(data, [*keys[:i], name, *keys[i + 1:]])
            return found
    return [(list(keys), lookup(data, keys))]


def label(entry):
    """How a check names itself in the log: its key path, and "(count)" for a count."""
    return f"{entry['key']}" + (" (count)" if entry.get("count") else "")


def value_at(data, entry):
    """The checked value: the one at the key path, or with "count" the length of
    the list there."""
    value = lookup(data, entry["key"])
    if entry.get("count"):
        if not isinstance(value, list):
            raise TypeError(f"'count' needs a list, found {type(value).__name__}")
        return len(value)
    return value


def _number(v):
    return isinstance(v, (int, float)) and not isinstance(v, bool)


def check_bound(data, entry, mode):
    """A bound on the produced value alone: "max" an upper bound, "min" a lower one.

    For iteration counts and residuals the reference is a budget, not a number to
    reproduce: a solve that takes 9 iterations where the reference took 7 is not a
    regression, one that takes 40 is. Likewise an overlap of 0.998 where the
    reference had 0.9995 is not a regression, one of 0.6 is. The reference file
    is not consulted.
    """
    keys, bound = label(entry), entry[mode]
    try:
        found = expand(data, entry["key"])
    except (LookupError, TypeError) as e:
        print(f"key {keys} not found in the output: {type(e).__name__}: {e}")
        return False
    # With a wildcard the bound applies to every selected value; the first
    # one that breaks it fails the check, named by its own key path.
    for path, value in found:
        name = label({**entry, "key": path})
        if entry.get("count"):
            if not isinstance(value, list):
                print(f"key {name}: 'count' needs a list, found {type(value).__name__}")
                return False
            value = len(value)
        if not _number(value):
            print(f"key {name} is {value!r}, not a number; '{mode}' needs a numeric value")
            return False
        ok = value <= bound if mode == "max" else value >= bound
        word = ("within" if ok else "exceeds") if mode == "max" else ("meets" if ok else "below")
        if not ok or not has_wildcard(entry):
            print(f"key {name} {word} {mode} {bound}: {value}")
        if not ok:
            return False
    if has_wildcard(entry):
        where = [i for i, k in enumerate(entry["key"]) if is_wildcard(k)]
        print(f"key {keys}: all {len(found)} selected values "
              f"{'within' if mode == 'max' else 'meet'} {mode} {bound}: "
              + ", ".join("/".join(str(path[i]) for i in where) + f"={v}" for path, v in found))
    return True


def check_equals(data, entry):
    """The produced value is exactly `equals` (any JSON value: a string, a
    number, a bool, an object). The reference file is not consulted, so a fixed
    fact of the run -- what the ground state started from -- is checked without
    regenerating a reference. Numbers compare exactly; use tol for values."""
    keys, wanted = label(entry), entry["equals"]
    try:
        found = expand(data, entry["key"])
    except (LookupError, TypeError) as e:
        print(f"key {keys} not found in the output: {type(e).__name__}: {e}")
        return False
    for path, value in found:
        name = label({**entry, "key": path})
        if entry.get("count"):
            value = len(value) if isinstance(value, list) else value
        ok = value == wanted and type(value) is type(wanted)
        print(f"key {name} {'equals' if ok else 'differs from'} {wanted!r}"
              + ("" if ok else f": {value!r}"))
        if not ok:
            return False
    return True


def check_rtol(out, ref, entry, rtol, allow_zero=False):
    """|out - ref| <= rtol * |ref|.

    A reference of exactly zero makes the bound zero, so the check is either
    vacuous or unpassable depending on how you read it; it is rejected unless
    allow_zero, in which case it degenerates to an exact match (the physics is a
    symmetry zero and the run must reproduce it).
    """
    keys = label(entry)
    try:
        v1, v2 = value_at(out, entry), value_at(ref, entry)
    except (LookupError, TypeError) as e:
        print(f"key {keys} not found in both files: {type(e).__name__}: {e}")
        return False
    if not (_number(v1) and _number(v2)):
        print(f"key {keys} is not numeric in both files ({v1!r}, {v2!r}); 'rtol' needs numbers")
        return False
    if v2 == 0 and not allow_zero:
        print(f"key {keys} has reference value 0, so a relative tolerance is meaningless; "
              "use 'tol', or set \"allow_zero\": true if the zero is the physics")
        return False
    bound = abs(rtol * v2)
    diff = abs(v1 - v2)
    ok = diff <= bound
    print(f"key {keys} {'agrees to' if ok else 'differs gt'} rtol {rtol}: {v1} {v2} "
          f"diff {diff} bound {bound}")
    return ok


def check_tol(out, ref, entry, tol):
    """Absolute tolerance for floats (<=, so 0 means exact); ints, strings,
    booleans and anything else compare exactly. The semantics of
    test_utilities.madjsoncompare.compare, on values found by value_at."""
    keys = label(entry)
    try:
        v1, v2 = value_at(out, entry), value_at(ref, entry)
    except (LookupError, TypeError) as e:
        print(f"key {keys} not found in both files: {type(e).__name__}: {e}")
        return False
    diff = "is different"
    if type(v1) is float:
        if not _number(v2):
            print(f"key {keys} is not numeric in both files ({v1!r}, {v2!r})")
            return False
        diff = abs(v1 - v2)
        ok = diff <= tol
    else:
        ok = v1 == v2
        if ok:
            diff = ""
    print(f"key {keys} {'agrees to' if ok else 'differs gt'} {tol}: {v1} {v2} {diff}")
    if not ok:
        return False

    # A reference value no larger than its own tolerance makes the check
    # vacuous: every conceivable result passes, so it survives any
    # regression. Exactly 0.0 is the common case -- a field the workflow
    # never populated, which is what several of the older hand-written
    # scripted tests compare for `scf_total_energy` -- but a dark state's
    # 1e-26 oscillator strength checked to 1e-3 is just as empty. Require an
    # explicit opt-in where the near-zero is the physics (a
    # symmetry-vanishing dipole, a gradient at a stationary point).
    if isinstance(v2, float) and abs(v2) <= tol and not entry.get("allow_zero"):
        print(f"key {keys} has reference value {v2!r}, within its own tolerance "
              f"{tol} -- this check cannot fail. Compare a key that carries a "
              "value, or set \"allow_zero\": true if the near-zero is physical.")
        return False
    return True


def load_json(path):
    with open(path) as f:
        return json.load(f)


def compare(output, reference, checks):
    """Compare the declared keys. A missing key is a failure.

    `output` and `reference` are each a path, used for every check, or a dict
    from file kind (FILES) to path; a check reads the kind its "file" names
    (default calc_info). A file is read only if some check names it.

    Each entry names a key path and one or more of:
      tol   absolute tolerance against the reference (0 = exact; ints/strings/bools exact)
      rtol  relative tolerance against the reference
      max   upper bound on the produced value alone (reference not consulted)
      min   lower bound on the produced value alone (reference not consulted)
      equals  the produced value exactly, any JSON value (reference not consulted);
            it is the entry's only mode
    `max` and `min` may be combined with each other and with `tol` or `rtol`; an
    entry with only bounds never reads the reference value. Any other field
    fails the check. A key with a wildcard ({"match": "dipole_*"}) selects
    every matching key of an object; it is valid only with `max`/`min`, which
    then bound every selected value. With "count": true the checked value is the length of
    the list at the key path.
    """
    cache = {}

    def data(paths, kind):
        path = paths if not isinstance(paths, dict) else paths.get(kind)
        if path is None:
            raise LookupError(f"no {kind} file was given")
        if path not in cache:
            if not Path(path).is_file():
                raise LookupError(f"{path} does not exist")
            cache[path] = load_json(path)
        return cache[path]

    success = True
    for entry in checks:
        keys = entry["key"]
        unknown = sorted(set(entry) - ENTRY_FIELDS)
        if unknown:
            # A misspelt or unsupported mode would otherwise fall through to an
            # exact comparison (how "min" was silently ignored before it existed).
            print(f"key {keys}: unknown field(s) {unknown}; a check may carry "
                  f"{sorted(ENTRY_FIELDS)}")
            success = False
            continue
        if "equals" in entry and any(m in entry for m in ("tol", "rtol", "max", "min", "allow_zero")):
            print(f"key {keys}: 'equals' is the entry's only mode; it does not combine with "
                  "'tol', 'rtol', 'max', 'min' or 'allow_zero'")
            success = False
            continue
        if has_wildcard(entry) and "equals" not in entry and ("tol" in entry or "rtol" in entry
                                    or not ("max" in entry or "min" in entry)):
            print(f"key {keys}: a wildcard ({{\"match\": ...}}) is only valid with 'max' or "
                  "'min', and not with 'tol' or 'rtol'")
            success = False
            continue
        kind = entry.get("file", DEFAULT_FILE)
        if kind not in FILES:
            print(f"key {keys}: unknown file {kind!r}; expected one of {FILES}")
            success = False
            continue
        try:
            out = data(output, kind)
            # An entry with only bounds (`max`, `min`) or `equals` never reads
            # the reference.
            bounded = "max" in entry or "min" in entry or "equals" in entry
            needs_reference = "tol" in entry or "rtol" in entry or not bounded
            ref = data(reference, kind) if needs_reference else None
        except (LookupError, OSError, ValueError) as e:
            print(f"key {keys} ({kind}): {e}")
            success = False
            continue
        if "equals" in entry:
            success = check_equals(out, entry) and success
            continue
        for mode in ("max", "min"):
            if mode in entry:
                success = check_bound(out, entry, mode) and success
        if bounded and "tol" not in entry and "rtol" not in entry:
            continue
        if "rtol" in entry:
            success = check_rtol(out, ref, entry, entry["rtol"],
                                 entry.get("allow_zero", False)) and success
            continue
        success = check_tol(out, ref, entry, entry.get("tol", 0.0)) and success
    return success


def recorded_errors(output, kind):
    """The failure messages a run recorded: in results.json, each entry with
    status "failed" (its error.message); in calc_info.json, each task_failed
    entry's error."""
    with open(output) as f:
        data = json.load(f)
    if kind == "results":
        return [c.get("error", {}).get("message", "") for c in data.get("calculations", [])
                if c.get("status") == "failed"]
    return [t.get("error", "") for t in data.get("tasks", []) if t.get("type") == "task_failed"]


def check_expected_error(output, exitcode, expected, kind=DEFAULT_FILE):
    """A refusal case passes only if the run was refused, loudly, for the stated reason.

    madqc must exit non-zero AND record the failure whose message contains
    `expected` (Workflow::run writes it before rethrowing): with kind "results"
    as an entry of results.json with "status": "failed", otherwise as a
    `task_failed` entry of calc_info.json. A run that succeeds, a crash that
    leaves no record, and a failure for some other reason all fail the case --
    a refusal test that any error satisfies would pass on a segfault.
    """
    if exitcode == 0:
        print(f"FAILED: expected the run to be refused ({expected!r}), but it exited 0")
        return False
    if not output.is_file():
        print(f"FAILED: exit code {exitcode} but no {output.name} records why")
        return False
    errors = recorded_errors(output, kind)
    if any(expected in e for e in errors):
        print(f"refused as expected: {expected!r}")
        return True
    print(f"FAILED: expected a task_failed error containing {expected!r}; recorded: {errors}")
    return False


def check_input_refusal(logfile, exitcode, expected, results):
    """A deck refused while it is read ("file": "input"): madqc exits non-zero
    before any work, so no results.json exists and the reason is in the log."""
    if exitcode == 0:
        print(f"FAILED: expected the deck to be refused ({expected!r}), but the run exited 0")
        return False
    if results.is_file():
        print(f"FAILED: {results.name} exists, so the run started work before refusing the deck")
        return False
    if expected in logfile.read_text(errors="replace"):
        print(f"refused at input as expected: {expected!r}")
        return True
    print(f"FAILED: the log does not contain {expected!r}")
    return False


def check_expected_files(workdir, patterns):
    """Every glob in `patterns` (relative to workdir) must match at least one file.

    For side outputs that the result files do not carry but the case must still
    produce -- e.g. the excited-state analysis JSON next to the calc dir.
    """
    ok = True
    for pat in patterns:
        hits = sorted(workdir.glob(pat))
        if hits:
            print(f"expected file present: {pat} -> {hits[0].relative_to(workdir)}")
        else:
            print(f"FAILED: no file matches {pat!r} under {workdir}")
            ok = False
    return ok


def external_reference_source(case):
    """The `reference_source` a case's reference declares, or None.

    A reference that holds another code's numbers (e.g. DALTON's) says so in a
    top-level `reference_source`; --update would replace them with this run's
    own result and turn the check into MADNESS against itself."""
    for ref in sorted((case / "reference").glob("*.json")):
        try:
            src = json.loads(ref.read_text()).get("reference_source")
        except (OSError, ValueError, AttributeError):
            continue
        if src:
            return src
    return None


def update_reference(case, outputs, report, names):
    """Copy each produced file to reference/ under its reference name."""
    refdir = case / "reference"
    refdir.mkdir(exist_ok=True)
    for output, name in zip(outputs, names):
        shutil.copy2(output, refdir / name)
        print("updated reference:", refdir / name)
    if report.is_file():
        shutil.copy2(report, refdir / report.name)
        print("updated reference:", refdir / report.name)


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--case", required=True, help="path to the qctest case directory")
    ap.add_argument("--update", action="store_true",
                    help="overwrite the checked-in reference with this run's results")
    ap.add_argument("--clean", action="store_true",
                    help="erase the working directory even if it is not recognised as scratch")
    args = ap.parse_args()

    case = Path(args.case).resolve()
    if not case.is_dir():
        sys.exit(f"qctest: no such case directory: {case}")
    workdir = Path.cwd().resolve()
    if args.update:
        source = external_reference_source(case)
        if source:
            sys.exit(f"qctest: {case.name}'s reference is not a MADNESS run "
                     f"(reference_source: {source}); refusing --update, which would "
                     "overwrite it with this run's own result")
    check = load_check(case, args.update)

    print(f"qctest case: {case.name}")
    print(f"description: {check.get('description', '(none)')}")
    print(f"case dir   : {case}")
    print(f"work dir   : {workdir}")

    reason = should_skip(check.get("requires", {}))
    if reason:
        print(f"SKIPPED: {reason}")
        return SKIP

    clean_workdir(case, workdir, args.clean)
    runscript = stage(case, workdir)
    if not runscript.is_file():
        sys.exit(f"qctest: {case} has no run.sh")

    exitcode = run(runscript, workdir / f"{case.name}.run.log")
    if exitcode == SKIP:
        print("SKIPPED: run.sh returned 77")
        return SKIP

    files = output_files(case, workdir, check)
    # The human-readable log <prefix>.out, named like calc_info.json (which a
    # ground-state or response run does not write).
    report = workdir / files["calc_info"][0].name.replace(".calc_info.json", ".out")

    if check.get("expect_error"):
        if args.update:
            print("note: refusal case -- no reference to update")
            return 0
        # The case's "file" names where the failure is recorded (default calc_info).
        kind = check.get("file", DEFAULT_FILE)
        if kind == "input":
            ok = check_input_refusal(workdir / f"{case.name}.run.log", exitcode,
                                     check["expect_error"], files["results"][0])
            print("final success:", ok)
            return 0 if ok else 1
        if kind not in FILES:
            sys.exit(f"qctest: unknown file {kind!r}; expected one of {FILES}")
        ok = check_expected_error(files[kind][0], exitcode, check["expect_error"], kind)
        print("final success:", ok)
        return 0 if ok else 1

    # The files the checks read; before a case has checks (--update of a new
    # case), every result file the run produced.
    kinds = (file_kinds(check.get("checks", []))
             or [kind for kind in FILES if files[kind][0].is_file()])
    if not kinds:
        print("FAILED: the run produced neither "
              + " nor ".join(str(files[kind][0].relative_to(workdir)) for kind in FILES))
        return 1
    for kind in kinds:
        if not files[kind][0].is_file():
            print(f"FAILED: expected result file {files[kind][0].relative_to(workdir)} was not produced")
            return 1

    if args.update:
        update_reference(case, [files[kind][0] for kind in kinds], report,
                         [files[kind][1].name for kind in kinds])
        return 0

    # A reference is needed only for the kinds some check compares against it
    # (tol/rtol, or no bound); equals/min/max read the produced value alone.
    for kind in kinds:
        reads_reference = any(
            entry.get("file", DEFAULT_FILE) == kind
            and ("tol" in entry or "rtol" in entry
                 or not ("max" in entry or "min" in entry or "equals" in entry))
            for entry in check.get("checks", []))
        if reads_reference and not files[kind][1].is_file():
            print(f"FAILED: no reference at {files[kind][1]}; generate it with --update")
            return 1

    ok = compare({kind: files[kind][0] for kind in kinds},
                 {kind: files[kind][1] for kind in kinds}, check["checks"])
    ok = check_expected_files(workdir, check.get("expect_files", [])) and ok
    expect_exit = check.get("expect_exit", "zero")
    if expect_exit not in ("zero", "nonzero"):
        sys.exit(f"qctest: unknown expect_exit {expect_exit!r}; expected 'zero' or 'nonzero'")
    exit_ok = (exitcode != 0) if expect_exit == "nonzero" else (exitcode == 0)
    if not exit_ok:
        print(f"FAILED: expected exit {expect_exit}, got {exitcode}")
    print("final success:", ok and exit_ok)
    return 0 if (ok and exit_ok) else 1

if __name__ == "__main__":
    sys.exit(main())
