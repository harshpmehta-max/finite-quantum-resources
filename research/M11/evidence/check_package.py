"""Bounded integrity/count smoke check only; no mathematical certificate replay."""
import csv
import hashlib
import json
import re
from decimal import Decimal
from pathlib import Path

EVIDENCE = Path(__file__).resolve().parent
PAPER = EVIDENCE.parent


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    original = json.loads((EVIDENCE / "ORIGINAL_ASSET_MANIFEST.json").read_text())
    inherited = json.loads((EVIDENCE / "INHERITED_V2_MANIFEST.json").read_text())
    for entry in original["members"] + inherited["members"]:
        path = PAPER / entry["relative_path"]
        assert path.stat().st_size == entry["bytes"], path
        assert digest(path) == entry["sha256"], path

    saved = EVIDENCE / "inherited_v2"
    intervals = json.loads((saved / "M11-W26-fresh-rational-intervals.json").read_text())
    with (saved / "W26_spectra_certified_13_places.csv").open(newline="") as stream:
        displays = list(csv.DictReader(stream))
    grid = json.loads(
        (EVIDENCE / "original_cycle6/mub/primary_grid.json").read_text(),
        parse_float=Decimal,
    )
    labels = {(int(row["q"]), row["trace_label"]) for row in displays}
    assert labels == {(row[0], row[1]) for row in intervals}
    assert len(intervals) == len(labels) == len(grid) == 55
    assert sum(len(row[2]) for row in intervals) == 1031
    assert sum(item[2] for row in intervals for item in row[2]) == len(displays) == 1055
    assert len({(row["q"], row["t"]) for row in grid}) == 53
    assert all(re.fullmatch(r"-?\d+\.\d{13}", row["certified_decimal_13"]) for row in displays)
    acceptance = json.loads((saved / "W26_precision_acceptance.json").read_text())
    assert acceptance["strict_13_place_containment"] is True
    assert acceptance["14_place_failures"] == 5
    print(json.dumps({
        "scope": "Package byte integrity, JSON/CSV dimensions, and saved-status reading only",
        "original_assets_sha256_matched": len(original["members"]),
        "inherited_v2_assets_sha256_matched": len(inherited["members"]),
        "trace_labels": 55,
        "distinct_parameter_pairs": 53,
        "isolating_intervals": 1031,
        "eigenvalues_with_multiplicity": 1055,
        "display_decimal_places": 13,
        "inherited_precision_status": "All saved 13-place cells accepted; five 14-place failures retained",
        "certificate_or_interval_replay_performed": False,
        "eigensolver_or_search_performed": False,
    }, indent=2))


if __name__ == "__main__":
    main()
