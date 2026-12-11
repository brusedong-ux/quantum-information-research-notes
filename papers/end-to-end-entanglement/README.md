# Certifying End-to-End Entanglement from Separable Nearest-Neighbor Marginals

Dong-Dong Dong · Preprint, 11 December 2026

[Read the paper](end-to-end-entanglement.pdf) · [Download proof certificates (ZIP)](end-to-end-entanglement-certificates.zip) · [Browse proof files](certificates/) · [Paper webpage](https://brusedong-ux.github.io/quantum-information-research-notes/papers/end-to-end-entanglement/)

For every open qubit chain with three or more sites, the paper constructs separable nearest-neighbor marginals that force genuine multipartite entanglement in every compatible state and single out the endpoints as the only entangled two-qubit pair. For an explicit family, both certification radii scale as the inverse cube of the number of sites.

The [verification instructions](certificates/README.txt) describe three exact arithmetic checks and their expected output.

The first two scripts print `PASS`. The four-site check `verify_upper_spin.py` prints `Exact` when the edge moments match and reports `uncorrected` as the expected result of omitting the parity correction.
