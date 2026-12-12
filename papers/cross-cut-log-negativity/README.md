# Logarithmic-negativity sharing and global entanglement bounds

Dong-Dong Dong · Preprint, 12 December 2026

[Read the paper](MS7-LogNegativity.pdf) · [Download proof certificates (ZIP)](cross-cut-log-negativity-certificates.zip) · [Verification instructions](certificates/) · [Paper webpage](https://brusedong-ux.github.io/quantum-information-research-notes/papers/cross-cut-log-negativity/)

## Results and scope

For a pure multiqubit state, the paper bounds the sum of powers of the ordinary logarithmic negativities of all two-qubit pairs crossing a chosen cut, at fixed global logarithmic negativity. For a mixed state, fixing this pair sum gives a sharp lower bound on global logarithmic convex-roof extended negativity. This global measure takes the convex roof of ordinary negativity before taking the logarithm.

| Cut | Pure-state bound | Mixed-state sharp lower bound |
| --- | --- | --- |
| Single focal qubit | α ≥ 2 (optimal) | α ≥ 2 |
| Four qubits, two versus two | α ≥ 35/16 | α ≥ 653/256 |
| Arbitrary multiqubit cut | α ≥ 149/40 | α ≥ 149/40 |

These ranges cover the full piecewise boundary. The first branch of the four-qubit pure-state bound already holds for α ≥ 131/64. A four-qubit spin-one singlet violates the pure-state boundary at α = 2. It gives a necessary exponent of approximately 2.04885649 on every cut with at least two qubits on each side. The optimal uniform exponent on these cuts remains open.

## Verification

The [verification instructions](certificates/) explain which checks accompany each appendix. The [proof archive](cross-cut-log-negativity-certificates.zip) contains the current certificates and replay commands. The analytic arguments are in the paper.
