"""Read-only packaged-file binding check; no spectral or logarithmic replay."""
import hashlib
import json
from pathlib import Path
import zipfile

import numpy as np


def sha(payload):
    return hashlib.sha256(payload).hexdigest()


root = Path(__file__).resolve().parents[1]
evidence = root / "evidence"
manifest = json.loads((evidence / "FILE_MANIFEST.json").read_text())
for item in manifest["files"]:
    payload = (root / item["file"]).read_bytes()
    assert sha(payload) == item["sha256"], item["file"]
    assert len(payload) == item["bytes"], item["file"]

archive = evidence / "original/Cycle_6_Spectra_and_Certificates.zip"
assert sha(archive.read_bytes()) == "b0328da43a060da1fdc1dcefbb0e8f07d07f5bcb9f7d47122c398f2255e711f7"
prior = [json.loads(line) for line in (evidence / "recovered/M12-six-gram-replay.jsonl").read_text().splitlines()]
assert {(r["q"], r["seed"]) for r in prior} == {(q, s) for q in (3, 4, 5) for s in (211, 809)}
rows = []
with zipfile.ZipFile(archive) as z:
    for item in manifest["files"]:
        name = item["file"]
        if name.startswith("evidence/original/") and not name.endswith(".zip"):
            member = name.removeprefix("evidence/original/")
            assert (root / name).read_bytes() == z.read(member), member
    for record in prior:
        q, seed = record["q"], record["seed"]
        raw = evidence / f"original/rectangular/grams_{q}_{seed}.npz"
        assert sha(raw.read_bytes()) == record["original_npz_sha256"]
        d, m = q ** 3, q ** 2
        with np.load(raw, allow_pickle=False) as f:
            assert set(f.files) == {"real", "imag"}
            assert all(f[k].shape == (m, d * (d - 1) // 2) for k in ("real", "imag"))
            assert all(np.issubdtype(f[k].dtype, np.integer) for k in ("real", "imag"))
        rounded = evidence / f"recovered/M12-rounded-eigenvectors-{q}-{seed}.npz"
        digest = hashlib.sha256()
        with np.load(rounded, allow_pickle=False) as f:
            assert set(f.files) == {"P", "Q", "scale"}
            assert int(f["scale"]) == 1 << 22
            assert all(f[k].shape == (m, d, d) for k in ("P", "Q"))
            assert all(np.issubdtype(f[k].dtype, np.integer) for k in ("P", "Q"))
            for i in range(m):
                for k in ("P", "Q"):
                    digest.update(f[k][i].astype("<i8", copy=False).tobytes(order="C"))
        assert digest.hexdigest() == record["round_array_sha256"]
        rows.append({"q": q, "seed": seed, "raw_shape": [m, d * (d - 1) // 2], "rounded_shape": [m, d, d], "original_digest_match": True, "rounded_canonical_digest_match": True})
    moment = json.loads(z.read("prime_and_moments.json"))
    stored = next(r for r in moment["moment_checks"] if int(r["q"]) == 1 << 192)
    symbolic = json.loads((evidence / "recovered/V14_prior_original_symbolic_acceptance.json").read_text())
    assert stored["monic_polynomial"] == symbolic["original_monic_polynomial"]
    assert stored["isolating_brackets"] == symbolic["original_isolating_intervals"]
    assert len(stored["monic_polynomial"]) == 4
    assert len(stored["isolating_brackets"]) == 3
area = json.loads((evidence / "recovered/M12-V14-directed-enclosures.json").read_text())
assert area["A"] == ["0.001381880299253035823242", "0.001381880299253035823243"]
assert area["B"] == ["0.667060985641890496898274", "0.667060985641890497207111"]
assert area["original_tolerance_metadata_recovered"] is False
print(json.dumps({
    "scope": "File/digest/shape and stored-value binding only; no eigensolve, residual replay, logarithmic evaluation, optimization or field sweep.",
    "manifest_files_checked": len(manifest["files"]),
    "archive_sha256_match": True,
    "rows": rows,
    "V14_stored_cubic_and_three_brackets_match": True,
    "V14_stored_area_ranges_match": True,
    "fixture_replays_run": False,
}, indent=2))
