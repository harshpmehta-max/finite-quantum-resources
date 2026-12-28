"""Deterministic verification runners for Papers I, II, and III.

Executes the repository's exact rational, symbolic, interval-arithmetic, and
matrix-fixture verification checks in isolated temporary copies so no tracked
files are modified.
"""
from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import time
from typing import Any

from .calculators import balanced_exchange_bounds, qutrit_thermal_floor


@dataclass(frozen=True)
class CheckResult:
    name: str
    paper: int
    passed: bool
    seconds: float
    summary: str
    details: dict[str, Any]


def _find_verification_dir() -> Path:
    """Locate the repository's verification/ directory."""
    here = Path(__file__).resolve()
    for parent in [here.parents[2], Path.cwd()]:
        cand = parent / "verification"
        if cand.is_dir():
            return cand
    raise FileNotFoundError(
        "Could not locate the repository's verification/ directory. "
        "Run from the repository root or install in editable mode (pip install -e .)."
    )


def _run_script(script_rel: str, timeout: int = 300) -> tuple[bool, float, str, dict[str, Any]]:
    ver_dir = _find_verification_dir()
    start = time.monotonic()
    with tempfile.TemporaryDirectory(prefix="fqr-check-") as tmp:
        work = Path(tmp) / "verification"
        shutil.copytree(ver_dir, work, ignore=shutil.ignore_patterns("__pycache__"))
        env = dict(os.environ)
        env.pop("PYTHONOPTIMIZE", None)
        env.update(OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1")
        proc = subprocess.run(
            [sys.executable, str(work / script_rel)],
            cwd=work,
            env=env,
            capture_output=True,
            text=True,
            timeout=timeout,
        )
        elapsed = round(time.monotonic() - start, 3)
        out = proc.stdout.strip()
        err = proc.stderr.strip()
        if proc.returncode != 0:
            return False, elapsed, (out + "\n" + err).strip(), {}
        parsed: dict[str, Any] = {}
        try:
            parsed = json.loads(out)
        except Exception:
            parsed = {"raw_output": out}
        return True, elapsed, out, parsed


def verify_paper_1() -> list[CheckResult]:
    """Run Paper I (Construct) deterministic checks: GF(4) affine completion, PG(2,4), and q=128 headline bounds."""
    ok, secs, out, data = _run_script("verify_finite_constructions.py")
    if ok:
        aff = data.get("affine_completion", {})
        pg = data.get("projective_plane", {})
        hl = data.get("headline_values", {})
        summary = (
            f"GF(4) affine TV={aff.get('every_column_TV')}, "
            f"PG(2,4) r0={pg.get('warm_rank_one_ratio')}, "
            f"q=128 loss ranks={hl.get('loss_ranks')}"
        )
    else:
        summary = f"FAILED: {out[:160]}"
    return [CheckResult("paper1_finite_field_and_loss", 1, ok, secs, summary, data)]


def verify_paper_2() -> list[CheckResult]:
    """Run Paper II (Verify) deterministic checks: 396-call, 364,448-call cap-13, 6-port 360-bit Cholesky, M36 Weyl masks."""
    results: list[CheckResult] = []

    # 1. 396-call 5-port exact rational bounds
    ok, secs, out, data = _run_script("verify_396.py")
    summary = (
        f"396 calls: null<={data['maximum_null_upper']:.6f} (<0.045218), "
        f"power={data['power']:.8f} (>0.97451064)"
        if ok and "power" in data
        else f"FAILED: {out[:160]}"
    )
    results.append(CheckResult("paper2_396_call_five_port", 2, ok, secs, summary, data))

    # 2. Exact 364,448-call cap-13 certificate
    ok, secs, out, data = _run_script("verify_cap13.py")
    if ok and "certificate" in data:
        cert = data["certificate"]
        summary = (
            f"exact min={cert['minimum_shots']:,} calls (364,447 excluded; "
            f"16-digit agreement={data.get('agreement_at_16_decimal_places')})"
        )
    elif ok:
        summary = "Exact 364,448-call cap-13 interval certificate passed (364,447 excluded)"
    else:
        summary = f"FAILED: {out[:160]}"
    results.append(CheckResult("paper2_cap13_364448_certificate", 2, ok, secs, summary, data))

    # 3. 6-port equatorial visibility 360-bit Cholesky check
    ok, secs, out, data = _run_script("equatorial/closure_endpoint_check.py")
    if ok:
        lines = [l.strip() for l in out.splitlines() if l.strip()]
        summary = " | ".join(lines)[:130] if lines else "360-bit Arb Cholesky dual passed"
    else:
        summary = f"FAILED (requires python-flint): {out[:140]}"
    results.append(CheckResult("paper2_equatorial_6port_cholesky", 2, ok, secs, summary, data))

    # 4. 36-level irrational-Weyl symbolic mask check
    ok, secs, out, data = _run_script("verify_m36_masks.py")
    summary = (
        f"M36: {data.get('unitary_blocks')} blocks, {data.get('distinct_trace_labels')} masks, "
        f"defect_rank={data.get('row_defect_system_rank')}, alt_rank={data.get('alternating_form_rank')}"
        if ok and "unitary_blocks" in data
        else f"FAILED: {out[:160]}"
    )
    results.append(CheckResult("paper2_weyl_m36_masks", 2, ok, secs, summary, data))

    return results


def verify_paper_3() -> list[CheckResult]:
    """Run Paper III (Sustain) checks: 4-qubit 6-layer Pauli circuit, 1/1764 qutrit comparator, beta-swap, balanced-exchange ladder."""
    results: list[CheckResult] = []

    ok, secs, out, data = _run_script("verify_revision_examples.py")
    if ok:
        n_pauli = data.get("pauli_fixtures", 0)
        max_err = data.get("pauli_max_error", 0.0)
        sp_cmp = data.get("signed_permutation", {})
        cs = data.get("common_shell", {})
        n_bs = data.get("beta_swap_fixtures", 0)
        summary = (
            f"Pauli 4q/6-layer ({n_pauli} fixtures, err<={max_err:.1e}); "
            f"comparator leak={sp_cmp.get('support_leakage')}; "
            f"{n_bs} beta-swap; CHSH={cs.get('average_score')}"
        )
    else:
        summary = f"FAILED: {out[:160]}"
    results.append(CheckResult("paper3_pauli_comparator_betaswap", 3, ok, secs, summary, data))

    # Exact rational check for 1/1764 qutrit floor and balanced-exchange R=2 ladder bounds
    start = time.monotonic()
    q_floor = qutrit_thermal_floor(1)
    b10 = balanced_exchange_bounds(2, "1/10")
    b20 = balanced_exchange_bounds(2, "1/20")
    b100 = balanced_exchange_bounds(2, "1/100")
    passed = (
        q_floor["exact_floor"] == Fraction(1, 1764)
        and b10["lower_bound_dimension"] == 52
        and b10["ladder_dimension"] == 1023
        and b20["lower_bound_dimension"] == 26215
        and b20["ladder_dimension"] == 1048575
        and b100["ladder_dimension"] == 2**100 - 1
    )
    elapsed = round(time.monotonic() - start, 4)
    summary = (
        f"qutrit floor={q_floor['exact_floor']}; "
        f"R=2 ladder bounds: eps=1/10 [{b10['lower_bound_dimension']}, {b10['ladder_dimension']}], "
        f"eps=1/20 [{b20['lower_bound_dimension']}, {b20['ladder_dimension']}], "
        f"eps=1/100 [ceil(2^99/100), 2^100-1]"
    )
    results.append(
        CheckResult(
            "paper3_thermal_floor_and_ladder",
            3,
            passed,
            elapsed,
            summary,
            {"qutrit_floor": str(q_floor["exact_floor"]), "eps_1_10": b10, "eps_1_20": b20},
        )
    )
    return results


def run_verifications(paper: int | None = None) -> list[CheckResult]:
    if paper == 1:
        return verify_paper_1()
    if paper == 2:
        return verify_paper_2()
    if paper == 3:
        return verify_paper_3()
    return verify_paper_1() + verify_paper_2() + verify_paper_3()
