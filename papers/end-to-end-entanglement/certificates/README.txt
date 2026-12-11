Verification certificates
Certifying End-to-End Entanglement from Separable Nearest-Neighbor Marginals

Run these commands from the certificate directory with Python 3.10 or later.
The scripts use the Python standard library.

  python verify_seed.py
  python verify_seed_and_bounds.py
  python verify_upper_spin.py

* verify_seed.py checks the seed marginals and the integer witness.
* verify_seed_and_bounds.py checks the published integer matrices and the
  arithmetic constants for the robustness estimate.
* verify_upper_spin.py compares all tested edge moments with their exact
  targets and gives a negative control without the parity correction.

The first two commands print PASS. The third prints the exact right-edge
moment with and without the correction. This four-site test complements
the proofs for arbitrary chain length in the manuscript.
