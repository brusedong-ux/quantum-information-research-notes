# Monogamy Fades in High Dimensions for Entanglement of Formation

**Author:** Dong-Dong Dong

For fixed finite tripartite dimensions, a finite monogamy exponent for entanglement of formation exists exactly when at least one subsystem is a qubit. The paper gives a dimension-dependent sharing bound at arbitrary total entanglement, determines the sharp weak-entanglement boundary, and quantifies the approach to the optimal retained fraction for two qutrit partners.

[Paper PDF](eof-monogamy.pdf) · [Proof certificates (ZIP)](eof-monogamy-certificates.zip) · [Preprint page](https://brusedong-ux.github.io/quantum-information-research-notes/papers/eof-monogamy/)

## Supplemental proofs

- [Qubit-partner proof](partner-certificate.pdf)
- [Fixed-dimension proofs](fixed-dimensions.pdf)
- [Optimal retention proof](optimal-retention-supplement.pdf)

Extract the certificate ZIP and run `python -B verify.py --workers 4`. The complete suite uses Python 3 and a 64-bit GCC C++17 compiler. The archive's README explains the verification commands.
