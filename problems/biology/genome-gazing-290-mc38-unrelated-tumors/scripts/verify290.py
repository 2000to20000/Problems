#!/usr/bin/env python3
"""Offline consistency checks for the Genome Gazing #290 folder.

Checks that the locked manifest, result tables, verdict file and report exist and
agree with each other. It does not decide whether the conjecture is confirmed or
refuted. It recomputes the true / false / undecidable mapping from the other verdict
fields, but it does not re-derive those fields from the matrices, and it does not
download anything.

Exit codes: 0 = all checks passed, 1 = a check failed, 2 = analysis not run yet.
Standard library only.
"""
from __future__ import annotations

import csv
import json
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
RESULTS = ROOT / "results"

MANIFEST_COLUMNS = ["run_accession", "bioproject", "group_label", "assay", "in_vitro", "notes"]
GROUP_LABELS = {"A", "B", "C", "4th", "control", "positive_control"}
ASSAYS = {"WES", "WGS", "RNA"}
IN_VITRO = {"yes", "no", "unknown"}
MATRICES = ["pairwise_snv_matrix.tsv", "pairwise_indel_matrix.tsv"]
OTHER_TABLES = ["germline_substrain.tsv", "sbs96_signatures.tsv"]
CORE_VERDICTS = {"true", "false", "undecidable"}
SCOPES = {"four_groups", "abc_only", "none"}
ABC_RESULTS = {"confirmed", "refuted", "partial", "not_run"}
FOURTH_TRACKS = {"dna_found", "rna_fallback"}
FOURTH_RESULTS = {
    "dna_unrelated", "dna_related", "dna_mislabeled_known_line", "dna_fails_clonality", "dna_gray",
    "rna_supports_unrelated", "rna_consistent_unrelated", "rna_subline_signal",
    "rna_mislabeled_known_line", "rna_inconclusive", "not_assessed",
}
# Fourth-tumor results that mean the fourth group adds no fourth unrelated tumor.
FOURTH_COLLAPSES = {
    "dna_related", "rna_subline_signal", "dna_mislabeled_known_line",
    "rna_mislabeled_known_line", "dna_fails_clonality",
}
FOURTH_DATA = {"dna_in_vitro", "rna_in_vivo", "none"}
HISTORICAL = {"consistent", "inconsistent", "refuted", "not_assessed"}

failures: list[str] = []


def fail(msg: str) -> None:
    failures.append(msg)
    print("FAIL:", msg)


def ok(msg: str) -> None:
    print("ok:", msg)


def read_tsv(path: Path) -> tuple[list[str], list[list[str]]]:
    with path.open(newline="") as fh:
        rows = [r for r in csv.reader(fh, delimiter="\t") if r and not r[0].startswith("#")]
    return (rows[0], rows[1:]) if rows else ([], [])


def check_manifest() -> list[str]:
    path = ROOT / "samples.tsv"
    header, rows = read_tsv(path)
    if header != MANIFEST_COLUMNS:
        fail(f"samples.tsv header is {header}, expected {MANIFEST_COLUMNS}")
        return []
    runs = []
    for i, r in enumerate(rows, start=2):
        if len(r) < len(MANIFEST_COLUMNS) - 1:
            fail(f"samples.tsv line {i}: too few columns")
            continue
        run, _bp, group, assay, vitro = r[0], r[1], r[2], r[3], r[4]
        if not re.fullmatch(r"[SED]RR\d+", run):
            fail(f"samples.tsv line {i}: run_accession {run!r} is not an SRR/ERR/DRR accession")
        if group not in GROUP_LABELS:
            fail(f"samples.tsv line {i}: group_label {group!r} not in {sorted(GROUP_LABELS)}")
        if assay not in ASSAYS:
            fail(f"samples.tsv line {i}: assay {assay!r} not in {sorted(ASSAYS)}")
        if vitro not in IN_VITRO:
            fail(f"samples.tsv line {i}: in_vitro {vitro!r} not in {sorted(IN_VITRO)}")
        runs.append(run)
    if len(runs) != len(set(runs)):
        fail("samples.tsv has duplicate run_accession values")
    if not runs:
        fail("samples.tsv has no runs")
    else:
        ok(f"samples.tsv: {len(runs)} runs")
    return runs


def check_matrix(name: str, runs: list[str]) -> None:
    path = RESULTS / name
    header, rows = read_tsv(path)
    if not header:
        fail(f"{name}: empty")
        return
    cols = header[1:]
    row_ids = [r[0] for r in rows]
    if cols != row_ids:
        fail(f"{name}: column labels and row labels differ (matrix must be square, same order)")
        return
    n = len(cols)
    values: dict[tuple[str, str], str] = {}
    for r in rows:
        if len(r) != n + 1:
            fail(f"{name}: row {r[0]} has {len(r) - 1} values, expected {n}")
            return
        for c, v in zip(cols, r[1:]):
            if not re.fullmatch(r"\d+", v.strip()):
                fail(f"{name}: non-integer count {v!r} at {r[0]} x {c}")
                return
            values[(r[0], c)] = v.strip()
    for a in cols:
        for b in cols:
            if values[(a, b)] != values[(b, a)]:
                fail(f"{name}: not symmetric at {a} x {b}")
                return
    missing = [x for x in runs if x not in cols]
    extra = [x for x in cols if x not in runs]
    if missing or extra:
        fail(f"{name}: manifest runs missing {missing}, ids not in manifest {extra}")
        return
    ok(f"{name}: {n} x {n}, symmetric, integer counts, matches manifest")


def check_table(name: str) -> None:
    header, rows = read_tsv(RESULTS / name)
    if not header or not rows:
        fail(f"{name}: missing header or data rows")
    else:
        ok(f"{name}: {len(rows)} rows, {len(header)} columns")


def fourth_established(v: dict) -> bool:
    """Fourth tumor established as unrelated to A, B and C (APPROACH.md 4.7 step 4)."""
    track, data, result = v.get("fourth_tumor_track"), v.get("fourth_tumor_data"), v.get("fourth_tumor_result")
    if result == "dna_unrelated":
        return track == "dna_found" and data == "dna_in_vitro"
    if result == "rna_supports_unrelated":
        return track == "rna_fallback" and data == "rna_in_vivo" and (RESULTS / "rna_fourth_power.tsv").exists()
    return False


def expected_verdict(v: dict) -> tuple[str, str]:
    """Apply APPROACH.md section 4.7 in order. Returns (core_claim, core_claim_scope)."""
    abc = v.get("abc_result")
    fourth = v.get("fourth_tumor_result")
    fourth_assessed = fourth not in (None, "not_assessed")
    if v.get("positive_control_passed") is not True:
        return "undecidable", "none"
    if abc == "refuted":
        return "false", ("four_groups" if fourth_assessed else "abc_only")
    if fourth in FOURTH_COLLAPSES:
        return "false", "four_groups"
    if abc == "confirmed" and fourth_established(v):
        return "true", "four_groups"
    if abc == "confirmed":
        return "undecidable", "abc_only"
    if abc == "not_run":
        return "undecidable", "none"
    return "undecidable", ("four_groups" if fourth_assessed else "abc_only")


def check_verdict() -> None:
    path = RESULTS / "verdict.json"
    try:
        v = json.loads(path.read_text())
    except json.JSONDecodeError as e:
        fail(f"verdict.json: invalid JSON ({e})")
        return
    core = v.get("core_claim")
    if core not in CORE_VERDICTS:
        fail(f"verdict.json: core_claim {core!r} not in {sorted(CORE_VERDICTS)}")
    scope = v.get("core_claim_scope")
    if scope not in SCOPES:
        fail(f"verdict.json: core_claim_scope {scope!r} not in {sorted(SCOPES)}")
    rationale = v.get("rationale")
    if not isinstance(rationale, str) or not rationale.strip():
        fail("verdict.json: rationale must be a non-empty one-sentence string")
    abc = v.get("abc_result")
    if abc not in ABC_RESULTS:
        fail(f"verdict.json: abc_result {abc!r} not in {sorted(ABC_RESULTS)}")
    if v.get("fourth_tumor_data") not in FOURTH_DATA:
        fail(f"verdict.json: fourth_tumor_data {v.get('fourth_tumor_data')!r} not in {sorted(FOURTH_DATA)}")
    if v.get("historical_subclaim") not in HISTORICAL:
        fail(f"verdict.json: historical_subclaim {v.get('historical_subclaim')!r} not in {sorted(HISTORICAL)}")
    if not isinstance(v.get("positive_control_passed"), bool):
        fail("verdict.json: positive_control_passed must be true or false")
    track = v.get("fourth_tumor_track")
    result = v.get("fourth_tumor_result")
    if track not in FOURTH_TRACKS:
        fail(f"verdict.json: fourth_tumor_track {track!r} not in {sorted(FOURTH_TRACKS)}")
    if result not in FOURTH_RESULTS:
        fail(f"verdict.json: fourth_tumor_result {result!r} not in {sorted(FOURTH_RESULTS)}")

    if isinstance(result, str) and result.startswith("dna_") and track != "dna_found":
        fail(f"verdict.json: fourth_tumor_result {result!r} requires fourth_tumor_track 'dna_found'")
    if isinstance(result, str) and result.startswith("rna_") and track != "rna_fallback":
        fail(f"verdict.json: fourth_tumor_result {result!r} requires fourth_tumor_track 'rna_fallback'")
    if result == "dna_unrelated" and v.get("fourth_tumor_data") != "dna_in_vitro":
        fail("verdict.json: 'dna_unrelated' requires fourth_tumor_data 'dna_in_vitro'")
    if track == "rna_fallback" and not (RESULTS / "rna_fourth_power.tsv").exists():
        fail("verdict.json: fourth_tumor_track is 'rna_fallback' but results/rna_fourth_power.tsv is missing")
    if v.get("positive_control_passed") is False and abc not in (None, "not_run"):
        fail("verdict.json: positive_control_passed is false, so abc_result must be 'not_run'")

    exp_core, exp_scope = expected_verdict(v)
    if core in CORE_VERDICTS and core != exp_core:
        fail(f"verdict.json: core_claim is {core!r} but the section 4.7 mapping gives {exp_core!r} "
             f"(positive_control_passed={v.get('positive_control_passed')!r}, abc_result={abc!r}, "
             f"fourth_tumor_result={result!r})")
    if scope in SCOPES and scope != exp_scope:
        fail(f"verdict.json: core_claim_scope is {scope!r} but the section 4.7 mapping gives {exp_scope!r}")
    if core in ("true", "false") and v.get("positive_control_passed") is not True:
        fail("verdict.json: 'true' or 'false' requires positive_control_passed = true")
    if core == "true" and scope != "four_groups":
        fail("verdict.json: 'true' requires core_claim_scope 'four_groups'")

    for e in v.get("evidence", []):
        if not (ROOT / e).exists():
            fail(f"verdict.json: evidence file {e} does not exist")
    ok(f"verdict.json: core_claim = {core!r} (scope {scope!r}, abc_result {abc!r}, fourth {result!r})")


def check_links(md: Path) -> None:
    text = md.read_text()
    for target in re.findall(r"\]\(([^)#\s]+)(?:#[^)]*)?\)", text):
        if re.match(r"[a-z]+:", target):
            continue
        if not (md.parent / target).exists():
            fail(f"{md.name}: broken relative link {target}")
    ok(f"{md.name}: relative links checked")


def main() -> int:
    manifest = ROOT / "samples.tsv"
    outputs = [RESULTS / n for n in MATRICES + OTHER_TABLES]
    if not manifest.exists() and not any(p.exists() for p in outputs):
        print("NOT RUN: samples.tsv and results tables are absent. The scaffold is in place; "
              "run the pipeline in HARNESS_PROMPT.md first.")
        return 2

    runs = check_manifest() if manifest.exists() else (fail("samples.tsv missing"), [])[1]
    for n in MATRICES:
        if (RESULTS / n).exists():
            check_matrix(n, runs)
        else:
            fail(f"results/{n} missing")
    for n in OTHER_TABLES:
        if (RESULTS / n).exists():
            check_table(n)
        else:
            fail(f"results/{n} missing")
    if (RESULTS / "verdict.json").exists():
        check_verdict()
    else:
        fail("results/verdict.json missing")
    report = ROOT / "REPORT.md"
    if report.exists():
        check_links(report)
    else:
        fail("REPORT.md missing")

    if failures:
        print(f"{len(failures)} check(s) failed")
        return 1
    print("All consistency checks passed. This does not establish the verdict.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
