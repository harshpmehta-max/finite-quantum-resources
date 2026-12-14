# Ancillary files

The frozen v3 manuscript retains the filenames paper.pdf and main.tex. The containing directory uses the established manuscript stem.

Run checks from a writable copy with Python assertions enabled. Follow anc/README.md for working directories, prerequisites and expected results. The assembly check verified hashes and input presence.

4 Python scripts and 1 mapped certificate or support files.

| File | Result or role |
|---|---|
| anc/determinant.py | §7. Earlier exact qubit GAD lower certificate. |
| anc/proofs/wh_pencil.py | Proposition 5.3. Nine exact interpolation checks and kernel dimension. |
| anc/resolvent-fixture.py | Resolvent appendix. Rational finite POVM identities. |
| anc/reverse_exact.json | Example 7.4 and §7. Recorded reverse-Choi interval data. |
| anc/reverse_exact.py | Example 7.4 and §7. One-use GAD tangent lower certificate in bits. |

SHA256SUMS.txt covers the payload. The thread-level checksum manifest also covers each per-paper checksum file.

The deposit sidecar preserves the TeX abstract verbatim. The publication date has month precision. The licence and companion DOI fields need author-confirmed values for deposit.
