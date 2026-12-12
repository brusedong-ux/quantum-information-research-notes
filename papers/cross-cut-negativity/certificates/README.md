# Cross-system negativity distribution in multiqubit systems

Verification scripts for the arithmetic certificates in the preprint by Dong-Dong Dong.

[Paper (PDF)](../MS7-Negativity.pdf) · [Paper webpage](https://brusedong-ux.github.io/quantum-information-research-notes/papers/cross-cut-negativity/) · [Certificate ZIP](../cross-cut-negativity-certificates.zip)

For the December 12 revision, see the [verification index](../../../verification/cross-cut-negativity/) for the new checks in Appendices E and F. This directory holds the earlier checkers.

## Run the checks

Use Python 3.12 and Node.js 24 to match the verified environment. Python uses only the standard library. The Node.js checker has no package dependencies. If your system names Python 3 `python3`, use that command in place of `python`.

From the repository root, run:

```sh
cd papers/cross-cut-negativity/certificates

# Theorem 1, Appendix A
python -B proofs/four-qubit/verify_direct.py

# Theorem 2, Appendix B
python -B proofs/arbitrary-cut/verify_coefficient12.py
python -B proofs/arbitrary-cut/two_cubic_verify.py
python -B proofs/arbitrary-cut/two_strong_heads_verify.py
python -B proofs/arbitrary-cut/joint_seven_halves_verify.py

# Four-qubit CREN bound, Appendix C
node proofs/four-qubit/check_pure_lift.mjs
python -B proofs/four-qubit/replay_pure_cone.py
python -B proofs/four-qubit/check_small_matching.py
```

If you downloaded the ZIP, start in the extracted directory that contains `proofs/` and run the same check commands.

## Expected results

- **Appendix A.** `verify_direct.py` reports 6,333 and 50,829 retained leaves for its two cases.
- **Appendix B.** The coefficient check reports 19 and 24 positive monomials. The cubic comparison and low-branch splits pass. The strong-head checker reports 1,615 weak-Bell boxes and 2,048 resource intervals. The main checker reports 251 local entropy intervals and 22,109 branch leaves.
- **Appendix C.** The independent Node.js and Python cone checks report 1,145,285 and 1,103,496 accepted leaves, respectively. The small-matching checker reports 917 leaves.

Every listed command should exit with status zero. Keep `lower4_verify.py` and `two_strong_heads_verify.py` next to `joint_seven_halves_verify.py`, which imports their interval and entropy routines. Appendix D reuses the arbitrary-cut scalar certificate after establishing the mixed-state estimates in the paper.
