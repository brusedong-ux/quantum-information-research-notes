# Verification package for the squared EOF bound

[Download the verification ZIP](./uniform-eof-square.zip) for Theorem 3 of [*Sharp Bounds on Pairwise Entanglement of Formation Across Multiqubit Bipartitions*, v3](https://doi.org/10.5281/zenodo.25309426). The archive contains the verifier source, interval certificate, proof note, and replay instructions for the scalar checks in Sec. S3 of the Supplemental Material.

Extract the ZIP into a new directory and run the commands from that directory. Use Python 3 with NumPy, a C++17 compiler, and assertions enabled in Python and C++.

On Windows with PowerShell and MinGW-w64:

```powershell
./tools/build-mingw.ps1 -Source ./square/middle/verify_square.cpp
python -B replay_square.py
```

On Linux or macOS:

```sh
c++ -std=c++17 -O3 square/middle/verify_square.cpp -o square/middle/verify_square
python3 -B replay_square.py
```

A successful replay ends with `PASS all scalar checks for the square theorem`. The replay verifies the finite scalar checks. The proof of the quantum-information reductions and the cited theorems are given separately in the manuscript and proof note.
