# L18 original affine-frequency witnesses

Inputs `L18_original_affine_loss.json` and `L18_prior_original_frequency_acceptance.json` are unchanged copies from the saved v2 archive. `verify_l18.py` is a newly packaged bounded reader checker. It does not invoke the original randomized search.

```sh
python3 -I -B anc/l18/verify_l18.py --check-expected
```

Python 3 standard library only. The command prints JSON and writes no files. It enumerates vertical lines x=s and nonvertical lines y=u*x+s over the six prime fields F5, F7, F11, F13, F17 and F19, compares all stored occupancies, checks the exact weights, losses, six ranks and gamma*K/q=a. Expected: PASS and total_line_checks=1086.

Original input hash and the fresh bounded acceptance output are in `checks/l18_acceptance.json` at package root. This certifies the six specified feasible sets; it is neither a new optimization nor an optimality certificate.
