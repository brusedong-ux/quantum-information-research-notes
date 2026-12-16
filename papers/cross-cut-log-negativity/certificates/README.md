# Proof certificates

These checks accompany Dong-Dong Dong's *Logarithmic-negativity sharing and global entanglement bounds*, revised 12 December 2026. In the [paper](https://doi.org/10.5281/zenodo.25308839), Appendix A proves the optimal single-qubit focal result. Appendix B proves the four-qubit pure-state boundary and gives the spin-one singlet counterexample. Appendix C covers arbitrary cuts. Appendix D gives the mixed-state minima.

Download and extract the [proof archive](../cross-cut-log-negativity-certificates.zip). From its top-level directory, run `python -B check_current.py` with assertions enabled. This checks the archive manifest, reruns the focal and arbitrary-cut checks, audits the low-branch source and regenerates the high-branch source. It also checks the exact integer inequalities certifying the spin-one counterexample at exponent 2.

The exponent-specific archives are under `updates/`.

| Result | Archive | Replay |
| --- | --- | --- |
| Four-qubit pure states, first branch, α ≥ 131/64 | `20261212-four-low-131-64.zip` | `python -B verify_131.py`. Compile `low.cpp` and run with `131 64` for the full interval traversal. |
| Four-qubit pure states, upper branch, α ≥ 35/16 | `20261213-four-high-35-16.zip` | `python -B verify_hashes.py`. Compile `high.cpp` and run with `35 16` for the full interval traversal. |
| Arbitrary cuts, pure and mixed states, α ≥ 149/40 | `20261212-all-cuts-log-149-40.zip` | `python -B replay.py`. |

The four-qubit mixed-state result still uses α ≥ 653/256. The archive includes its original source and run instructions in `README-20261207.md`; the browsable `verify.py` and `proofs/` are from that same December 7 snapshot. For the current claims, use the programs above. The complete analytic proofs and their cited inputs remain in the paper.
