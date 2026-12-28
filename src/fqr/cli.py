"""Command-line interface for finite-quantum-resources (`fqr`)."""
from __future__ import annotations

import argparse
import json
import sys

from . import __version__
from .calculators import (
    balanced_exchange_bounds,
    beta_swap_error,
    flat_bath_floor,
    flat_bath_required_dim,
    missing_mean_retention_threshold,
    norm_cap_vs_affine_plane,
    projective_plane_loss_ranks,
    qutrit_thermal_floor,
)
from .verifiers import CheckResult, run_verifications


def _print_verify_table(results: list[CheckResult]) -> None:
    headers = ("Check", "Paper", "Status", "Time(s)", "Certificate / Summary")
    rows = [
        (
            r.name,
            f"Paper {r.paper}",
            "PASS" if r.passed else "FAIL",
            f"{r.seconds:.3f}",
            r.summary,
        )
        for r in results
    ]
    widths = [max(len(h), *(len(row[i]) for row in rows)) for i, h in enumerate(headers)]
    # Cap summary column width nicely for clean terminal output
    widths[4] = min(widths[4], 96)
    sep = "+-" + "-+-".join("-" * w for w in widths) + "-+"
    fmt = "| " + " | ".join(f"{{:<{w}}}" for w in widths) + " |"
    print(sep)
    print(fmt.format(*headers))
    print(sep)
    for row in rows:
        clipped = list(row)
        if len(clipped[4]) > widths[4]:
            clipped[4] = clipped[4][: widths[4] - 3] + "..."
        print(fmt.format(*clipped))
    print(sep)
    passed = sum(1 for r in results if r.passed)
    print(f"Summary: {passed}/{len(results)} deterministic checks passed.")


def _serialize(obj):
    return str(obj)


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="fqr",
        description="Finite Quantum Resources: deterministic verification suite and closed-form resource calculators.",
    )
    parser.add_argument("--version", action="version", version=f"fqr {__version__}")
    sub = parser.add_subparsers(dest="command", required=True)

    # fqr verify
    p_ver = sub.add_parser("verify", help="Run deterministic mathematical verification checks.")
    grp = p_ver.add_mutually_exclusive_group(required=True)
    grp.add_argument("--all", action="store_true", help="Run all checks across Papers I, II, and III.")
    grp.add_argument("--paper", type=int, choices=[1, 2, 3], help="Run checks for a specific paper (1, 2, or 3).")
    p_ver.add_argument("--json", action="store_true", help="Output raw JSON report.")

    # fqr calc
    p_calc = sub.add_parser("calc", help="Evaluate exact closed-form resource formulas from Papers I–III.")
    csub = p_calc.add_subparsers(dest="calc_cmd", required=True)

    c_fb = csub.add_parser("flat-bath", help="Flat-bath dephasing/depolarization floor or required dimension.")
    c_fb.add_argument("--n", type=int, required=True, help="System dimension n.")
    c_fb.add_argument("--mode", choices=["dephasing", "depolarization"], default="dephasing")
    c_fb.add_argument("--s", type=int, help="Flat bath dimension s (computes exact error floor).")
    c_fb.add_argument("--eps", type=str, help="Target tolerance eps in [0,1) (computes minimum s).")

    c_bs = csub.add_parser("beta-swap", help="Exact qubit beta-swap half-diamond error e_s.")
    c_bs.add_argument("--z", type=str, required=True, help="Gibbs factor z = exp(-beta*E) in (0,1), e.g. 1/2.")
    c_bs.add_argument("--s", type=int, required=True, help="Thermal bath dimension s >= 1.")

    c_ex = csub.add_parser("exchange", help="Balanced-exchange thermal bath lower bound and explicit ladder dimension.")
    c_ex.add_argument("--R", type=int, required=True, help="Band degeneracy ratio R >= 2.")
    c_ex.add_argument("--eps", type=str, required=True, help="Half-diamond tolerance eps in (0,1), e.g. 1/100.")

    c_ret = csub.add_parser("retention", help="Missing-mean retention disk threshold p_disk = (h+K_H)/(S+K_H).")
    c_ret.add_argument("--h", type=str, required=True, help="Comparison bound h.")
    c_ret.add_argument("--S", type=str, required=True, help="Retained witness score S > h.")
    c_ret.add_argument("--K", type=str, required=True, help="Witness norm K_H = 2 sum_{i<j} |H_ij|.")

    c_loss = csub.add_parser("loss-ranks", help="Projective-plane PG(2,q) loss ranks at critical delta = 1/n.")
    c_loss.add_argument("--q", type=int, required=True, help="Prime-power order q >= 2.")

    c_nc = csub.add_parser("norm-cap", help="Norm-cap vs. affine-plane rank separation and noisy floor TV.")
    c_nc.add_argument("--q", type=int, required=True, help="Power-of-two field order q >= 4.")

    c_tf = csub.add_parser("thermal-floor", help="Bath-dimension-uniform qutrit thermal error floor 1/(36 C_LS(x)^2).")
    c_tf.add_argument("--x", type=str, default="1", help="Gibbs factor x = exp(-beta*Omega) in (0,1].")

    return parser


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)

    if args.command == "verify":
        paper = None if args.all else args.paper
        results = run_verifications(paper=paper)
        if args.json:
            payload = [
                {
                    "name": r.name,
                    "paper": r.paper,
                    "passed": r.passed,
                    "seconds": r.seconds,
                    "summary": r.summary,
                }
                for r in results
            ]
            print(json.dumps(payload, indent=2))
        else:
            _print_verify_table(results)
        return 0 if all(r.passed for r in results) else 1

    if args.command == "calc":
        if args.calc_cmd == "flat-bath":
            if args.s is not None:
                res = flat_bath_floor(args.n, args.s, mode=args.mode)
            elif args.eps is not None:
                res = flat_bath_required_dim(args.n, args.eps, mode=args.mode)
            else:
                parser.error("flat-bath requires either --s or --eps")
        elif args.calc_cmd == "beta-swap":
            res = beta_swap_error(args.z, args.s)
        elif args.calc_cmd == "exchange":
            res = balanced_exchange_bounds(args.R, args.eps)
        elif args.calc_cmd == "retention":
            res = missing_mean_retention_threshold(args.h, args.S, args.K)
        elif args.calc_cmd == "loss-ranks":
            res = projective_plane_loss_ranks(args.q)
        elif args.calc_cmd == "norm-cap":
            res = norm_cap_vs_affine_plane(args.q)
        elif args.calc_cmd == "thermal-floor":
            res = qutrit_thermal_floor(args.x)
        else:
            parser.error("Unknown calc subcommand")
        print(json.dumps(res, indent=2, default=_serialize))
        return 0

    return 1


if __name__ == "__main__":
    sys.exit(main())
