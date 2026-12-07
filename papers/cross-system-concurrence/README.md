# Cross-System Pairwise Entanglement — Lower Bounds on I-Concurrence and Trade-offs with Subsystem Purity

Dong-Dong Dong, Wen-Hao Zhang, Xue-Ke Song, Liu Ye, and Dong Wang · Preprint, 5 December 2026

[Read the paper](cross-system-pairwise-entanglement.pdf) · [Download proof certificates (ZIP)](cross-system-concurrence-certificates.zip) · [Verification instructions and source](certificates/) · [Paper webpage](https://brusedong-ux.github.io/quantum-information-research-notes/papers/cross-system-concurrence/)

The paper derives bounds on global I-concurrence from reduced two-qubit concurrences across a multiqubit cut. The accompanying certificate concerns Theorem 4 and Appendix B. It verifies the maximizing branch for the sum of nine squared cross-pair concurrences at fixed subsystem purity within the six-qubit symmetric paired family specified in the paper.

The [source snapshot](https://github.com/brusedong-ux/concurrence-six-qubit-certificates/tree/9d73b4a90b6d7fec46424b8f9a1de685ba8b451f) is the version from the certificate repository cited in the manuscript. The ZIP preserves that public snapshot, including its [citation metadata](certificates/CITATION.cff), factor inputs and expected reports. The [proof map](certificates/PROOF_MAP.md) relates the scripts to the paper. From the certificate directory, use Python 3.9 or newer to run `python verify_hashes.py` and `python run_checks.py`. Regenerating the symbolic projection factors requires MATLAB with the Symbolic Math Toolbox.
