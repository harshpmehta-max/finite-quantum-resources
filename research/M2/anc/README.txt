Numerical and exact checks for the paper
Python 3.13, SymPy 1.14.0 and NumPy 2.3.4. Run from this directory, with assertions enabled. A successful invocation exits zero. The output gives the exact fractions, interval bounds, or finite cases tested. The universal conclusions use the manuscript proofs.

python check_construction.py
python verify_cap13.py
python verify_dyadic_labels.py
python verify_final_formulas.py
python verify_marked_bath.py
python verify_masks.py
python verify_transition_examples.py
python verify_visibility.py

The cap-13 test compares two precisions, proves both errors below 1/20 at 364448 uses and proves miss probability above 1/20 at 364447 against one admissible guard. Marked-bath coverage concerns a different 396-shot test. The Appendix D check covers its specified finite instances. The construction and uniform quantitative proof appear in Theorems D.0 and D.1. The file factor.json is the visibility checker input. The formula checker uses symbolic identities and the marked-bath code includes floating-point diagnostics; read the assertions for the exact scope of each result.

Source build: run pdflatex -no-shell-escape Paper_2_Final.tex from the archive root three times, or until labels settle. The bibliography is inline. File hashes are in MANIFEST.txt in the ancillary directory. For redistribution permissions, refer to the licence granted by the author with a public release; no separate third-party licence is asserted here.
Recorded acceptance outputs by check:
check_construction.py -> expected/check_construction.txt
verify_cap13.py -> expected/verify_cap13.txt
verify_dyadic_labels.py -> expected/verify_dyadic_labels.txt
verify_final_formulas.py -> expected/verify_final_formulas.txt
verify_marked_bath.py -> expected/verify_marked_bath.txt
verify_masks.py -> expected/verify_masks.txt
verify_transition_examples.py -> expected/verify_transition_examples.txt
verify_visibility.py -> expected/verify_visibility.txt
