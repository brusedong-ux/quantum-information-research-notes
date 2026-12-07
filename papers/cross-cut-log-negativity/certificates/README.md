# Proof certificates for logarithmic-negativity sharing

These programs accompany Dong-Dong Dong's *Logarithmic-negativity sharing and global entanglement bounds* (7 December 2026). They verify the scalar inequalities used in Appendices A–D. The edge data are ordinary two-qubit logarithmic negativities. On mixed states the global resource is the base-two logarithm of one plus convex-roof extended negativity, with the convex roof taken before the logarithm.

## Run the complete check

Extract the ZIP, open a terminal in the directory containing `verify.py`, and run

```sh
python -B verify.py
```

Use Python 3.10 or newer with assertions enabled and GNU `g++` with C++17 and `__int128` support on PATH. All Python modules used by the checks belong to the standard library or are included here. The runner first verifies the source hashes in `SHA256SUMS.txt`. It then runs the projection certificate, the auxiliary Python checks and four compiled checks. It builds the executables in a temporary directory and statically links them on Windows. Completion prints `PASS all manuscript scalar certificates`.

The general-cut projection check is the longest part. To run disjoint bands of its 256 initial slabs on four processes, use `python -B verify.py --jobs 4`. The bands have the same union and terminal-box count as the serial check.

## Scope and expected results

| Manuscript result | Certificate and parameters | Expected output |
| --- | --- | --- |
| Appendix A. Single focal qubit, all receiver counts, base power 2 | `proofs/focal/20261207-cover-small-bases.py` uses `20261207-square-independent.py` | 669, 219 and 413 terminal boxes for the three finite base checks |
| Appendix B. Four-qubit pure states, low branch | `proofs/four-qubit/20261207-cross-row.cpp`, arguments `37 16` | 3,443,107 leaves |
| Appendix B. Four-qubit pure states, high branch | `proofs/four-qubit/20261207-high-witness.cpp`, arguments `1257 512` | 2,731 and 20,990,745 visited boxes on the two supports |
| Appendix C. General cuts, low branch and auxiliary edge costs | `proofs/matching/theorem3_low_transfer.py`, `theorem3_middle_edge_cost.py`, `theorem3_adjacent_cost.py` | 16 and 14 interval leaves; 564 leaves; 16,880 and 14,073 leaves, respectively |
| Appendix C. General cuts, upper branches, base power 3.99 | `proofs/matching/theorem3-projection-20261206.py 399/100` | 67,947 terminal boxes, maximum depth 31 |
| Appendix D. Four-qubit fixed-matching linear inequality | `proofs/mixed-state/20261207-matching-linear.cpp`, arguments `9 10` | 283,383 visited boxes |
| Appendix D. Four-qubit mixed states, high branch | `proofs/mixed-state/20261207-four-mixed-power.cpp`, arguments `653 256` | 701,159 visited boxes |

The low-branch checker in Appendix C verifies the physical first-branch input at 3.9 and an auxiliary enlarged list estimate at 79/20. The full mixed-state result on arbitrary cuts reuses the 3.99 certificate after the common-projection argument in Appendix D. The pure- and mixed-state four-qubit upper-branch thresholds have separate checks.

The two additional Python checks `proofs/four-qubit/20261207-high-obstruction.py` and `proofs/mixed-state/20261207-check-mixed-obstruction.py` verify exact tuples admitted by the respective scalar relaxations. Such a tuple limits that proof method. A physical counterexample requires a multiqubit state realizing the data.

## Proof inputs and supplemental derivations

The manuscript proves the quantum-to-scalar reductions, induction, attainment and transfer to higher powers. Its general-cut argument uses the matching and entropy bounds in the [companion ordinary-negativity manuscript](https://github.com/brusedong-ux/quantum-information-research-notes/blob/5f0f6a17b59fb5ad529e344cdcc30387af94e958/papers/MS7-Negativity.pdf) and the [selected-two-qubit entanglement-of-formation result, Theorem 1 and Supplement S24–S25](https://arxiv.org/html/2611.40180v1). The machine checks cover the remaining stated scalar comparisons. The optimal uniform base power 2 on arbitrary pure-state cuts remains a conjecture.

The [projection derivation](proofs/matching/theorem3-projection-20261206.txt) explains the normalized comparisons, and the [matching-cost derivation](proofs/matching/theorem3_net_cost.txt) details the additional entropy estimates. Both are working mathematical supplements. The runner uses the manuscript's final exponents. The optional `proofs/matching/theorem3_endpoint_audit.py` uses an alternative endpoint implementation for the same physical comparisons at 3.99. Its different enclosures yield 66,588 terminal boxes at maximum depth 31 when all slabs are covered. Its command-line options are available with `--help`.
