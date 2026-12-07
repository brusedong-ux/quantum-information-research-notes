# Logarithmic-negativity sharing and global entanglement bounds

Dong-Dong Dong · Preprint, 7 December 2026

[Read the paper](MS7-LogNegativity.pdf) · [Download proof certificates (ZIP)](cross-cut-log-negativity-certificates.zip) · [Browse verification instructions and source](certificates/) · [Paper webpage](https://brusedong-ux.github.io/quantum-information-research-notes/papers/cross-cut-log-negativity/)

## Results and scope

For a pure multiqubit state, the paper bounds the sum of powers of the ordinary logarithmic negativities of all two-qubit pairs crossing a chosen cut, at fixed global logarithmic negativity. For a mixed state, fixing this pair sum gives a sharp lower bound on global logarithmic convex-roof extended negativity. This global measure takes the convex roof of ordinary negativity before taking the logarithm.

| Cut | Pure-state bound | Mixed-state sharp lower bound |
| --- | --- | --- |
| Single focal qubit | α ≥ 2 (optimal) | α ≥ 2 |
| Four qubits, two versus two | α ≥ 1257/512 | α ≥ 653/256 |
| Arbitrary multiqubit cut | α ≥ 3.99 | α ≥ 3.99 |

These ranges cover the full piecewise boundary. On arbitrary cuts the paper conjectures that the pure-state bound already holds at α = 2.

## Verification

The [certificate directory](certificates/) contains the programs and run instructions for the interval and scalar checks in the appendices. The [downloadable archive](cross-cut-log-negativity-certificates.zip) provides the same files for local use. The analytic arguments and their cited inputs are given in the manuscript.
