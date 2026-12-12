# Cross-system negativity distribution in multiqubit systems

Dong-Dong Dong · Ordinary negativity

[Paper (PDF)](../../papers/cross-cut-negativity/MS7-Negativity.pdf) · [Certificate ZIP](../../papers/cross-cut-negativity/cross-cut-negativity-certificates.zip) · [Paper webpage](https://brusedong-ux.github.io/quantum-information-research-notes/papers/cross-cut-negativity/)

The December 12 revision adds the certificates for α = 8/3 on arbitrary cuts (Appendix E) and α = 2 on 2|r cuts (Appendix F). The checks used in the earlier appendices remain available.

## December 12 revision

See the [replay instructions](proofs/december-2026/README.md) for Appendices E and F. Run the new checks from `proofs/december-2026/` in this directory or in the extracted ZIP. The archive also includes the supporting derivations.

## Running the earlier checks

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

Keep the directory layout intact. `joint_seven_halves_verify.py` imports routines from `lower4_verify.py` and `two_strong_heads_verify.py`. In the revised paper, Appendix D gives the mixed-state projection and inversion arguments.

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
