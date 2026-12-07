Equal and concentrated entanglement sharing across a four-qubit bipartition
Dong-Dong Dong

These files reproduce the verification for the exact concurrence-power
boundary at fixed subsystem purity. Run the Python checks with Python 3.9+
using only its standard library:

    python verify.py

The low-purity check terminates with 1,820 boxes. The two independent
high-purity checks terminate with 13,606 and 18,990 boxes. The final two
scripts print rigorous intervals for representative transition purities.
See the two explanatory files in verification/ for the high-purity proof.

The accompanying paper is available at:
https://brusedong-ux.github.io/quantum-information-research-notes/papers/four-qubit-entanglement-sharing/

The symbolic identities can also be checked with a Wolfram kernel:

    WolframKernel -script verification/stationarity.wl
    WolframKernel -script verification/paired_hessian.wl
    WolframKernel -script verification/curve_identities.wl
