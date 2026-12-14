"""Optional reader entry points to unchanged original verification routines.

These routines were NOT replayed during the finite M11 repair. No optimizer,
eigensolver, --build mode, or fixture-writing original main is called here.
"""
import argparse
import importlib.util
import json
import os
from pathlib import Path
import sys

ORIGINAL = Path(__file__).resolve().parent / "original_cycle6"
MUB = ORIGINAL / "mub"


def read(path):
    return json.loads(path.read_text())


def primal():
    import certify
    rows = read(MUB / "mub_results.json")
    for row in rows:
        value = certify.verify(row["q"], row["param"])
        assert str(value) == row["exact_dyadic_purity_trace_term"]
    return {"primal_and_tangent_linear_certificates": len(rows)}


def ranks():
    import numpy as np
    from certify import roots, trange
    from ranked import verify
    from weilmub import Field
    cache = {}
    counts = {}
    for kind, tables in [
        ("rank", [MUB / "rank_results.json"]),
        ("altrank", sorted(MUB.glob("altrank_*.json"))),
    ]:
        count = 0
        for table in tables:
            for row in read(table):
                q, name = row["q"], row["name"]
                if q not in cache:
                    field = Field(q)
                    field.mub()
                    cache[q] = (field, roots(field.p))
                field, root_intervals = cache[q]
                with np.load(MUB / f"{kind}_{q}_{name}.npz", allow_pickle=False) as data:
                    real, imag = data["U"], data["V"]
                    lower, upper = trange(q, name)
                    _, _, purity = verify(field, root_intervals, lower, upper, real, imag)
                    assert real.shape[1] == row["rank"]
                    if "purity_trace_squared_multiplier" in row:
                        assert str(purity) == row["purity_trace_squared_multiplier"]
                count += 1
        counts[kind + "_factors"] = count
    return counts


def polynomials():
    specification = importlib.util.spec_from_file_location("w26_exact_spectra", ORIGINAL / "exact_spectra.py")
    module = importlib.util.module_from_spec(specification)
    specification.loader.exec_module(module)
    calculated = module.results()
    assert calculated == read(ORIGINAL / "exact_witness_spectra.json")
    return {"stored_spectral_rows": len(calculated)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--scope", required=True, choices=["primal", "ranks", "polynomials", "all"])
    arguments = parser.parse_args()
    os.environ["OPENBLAS_NUM_THREADS"] = "1"
    os.environ["OMP_NUM_THREADS"] = "1"
    sys.dont_write_bytecode = True
    sys.path.insert(0, str(MUB))
    report = {"scope": arguments.scope, "read_only_original_routines": True}
    for name, function in [("primal", primal), ("ranks", ranks), ("polynomials", polynomials)]:
        if arguments.scope in [name, "all"]:
            report.update(function())
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
