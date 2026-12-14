# Complete supplied source mathematics

The directories M1 through M13 preserve the supplied source releases, including proofs beyond the three curated papers, mathematical examples, native scripts, certificates and finite inputs. `metadata/source_file_manifest.csv` accounts for each supplied file and records the original and repository digests. Private conversation URLs and presentation-only status wording are normalized; mathematical assumptions and failed/conditional branches are retained.

The main source PDFs are combined in `compendium/Complete_Source_Volumes.pdf`. Each volume directory also contains a reading note. The original TeX line counts are preserved by the editorial normalization, so the catalogue's source-line references remain useful.

Historical native checks have varied dependencies, including Sage, exact arithmetic packages and large finite payloads. The portable selected suite is in `verification/`. Passing that suite does not certify every historical script. Existing missing-data and proof-completion requirements remain in the catalogue.

One 53,348,472-byte native Gram matrix is stored as `M5/anc/cycle7/cycle4_base/gram.bin.gz`. The repository helper restores exactly the original bytes and verifies their SHA-256 digest. No mathematical data are discarded by this compression.
