# Cross-system negativity distribution in multiqubit systems

Dong-Dong Dong · Ordinary negativity

[Paper (PDF)](../../papers/cross-cut-negativity/MS7-Negativity.pdf) · [Certificate ZIP](../../papers/cross-cut-negativity/cross-cut-negativity-certificates.zip) · [Paper webpage](https://brusedong-ux.github.io/quantum-information-research-notes/papers/cross-cut-negativity/)

These nine scripts reproduce the finite arithmetic checks in Appendices A–D. The paper gives the analytic reductions and the cited inputs. The arbitrary-cut certificate checks the bound at α = 7/2. The four-qubit checks concern the 2|2 cut at α = 2.

## Running the checks

Use Python 3.12 and Node.js 24 to reproduce the tested environment. Both use only built-in libraries. If your Python 3 command is `python3`, substitute it for `python` below. Run the commands from the repository root. If you extracted the ZIP, start in the directory containing `proofs/` and skip the `cd` line.

```sh
cd verification/cross-cut-negativity

# Appendix A — four-qubit pure states
python -B proofs/four-qubit/verify_direct.py

# Appendix B — arbitrary cuts
python -B proofs/arbitrary-cut/verify_coefficient12.py
python -B proofs/arbitrary-cut/two_cubic_verify.py
python -B proofs/arbitrary-cut/lower4_verify.py
python -B proofs/arbitrary-cut/two_strong_heads_verify.py
python -B proofs/arbitrary-cut/joint_seven_halves_verify.py

# Appendix C — four-qubit convex-roof extended negativity
node proofs/four-qubit/check_pure_lift.mjs
python -B proofs/four-qubit/replay_pure_cone.py
python -B proofs/four-qubit/check_small_matching.py
```

Keep the directory layout intact. `joint_seven_halves_verify.py` imports routines from `lower4_verify.py` and `two_strong_heads_verify.py`. Appendix D uses the Appendix B arithmetic checks again after the mixed-state reduction.

## Expected results

Every command should exit with status 0. The two cone checks use different subdivisions, so their leaf counts differ.

| Script | Successful output |
| --- | --- |
| `verify_direct.py` | 6,333 and 50,829 retained leaves, both gap upper bounds negative |
| `verify_coefficient12.py` | 19 and 24 positive monomials |
| `two_cubic_verify.py` | Cubic entropy comparison and all normalized low-branch splits verified |
| `lower4_verify.py` | 9,045 terminal boxes |
| `two_strong_heads_verify.py` | 1,615 weak-Bell boxes and 2,048 resource intervals |
| `joint_seven_halves_verify.py` | 251 local entropy intervals and 22,109 branch leaves |
| `check_pure_lift.mjs` | 1,145,285 accepted leaves |
| `replay_pure_cone.py` | 1,103,496 accepted leaves |
| `check_small_matching.py` | 917 certified leaves |
