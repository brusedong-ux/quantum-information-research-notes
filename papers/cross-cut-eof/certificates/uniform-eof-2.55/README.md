# Multiqubit EOF boundary at 2.55

[Download the verification package](./uniform-eof-2.55.zip) for Theorem 3 of *Sharp Bounds on Pairwise Entanglement of Formation Across Multiqubit Bipartitions*. The scripts use the exact rational exponent 51/20. The Supplemental Material, Sec. S3, describes how the finite interval checks enter the proof. The archive includes the verifier source, Windows x64 libraries, and the interval records.

## Inspect the saved coverage

Extract the ZIP and run the following commands from its top-level directory. Use Python 3 with assertions enabled.

```powershell
python research/20261210-five-halves/outer/audit.py
```

The audit checks interval accounting, hashes, and closure from the saved records. Its final line starts with `PASS 51/20 full finite-domain audit`.

## Recompute the certificate

Run with 64-bit Python on Windows. NumPy proposes coefficients in the classified graph subroutine, and the verifier checks the resulting bounds using integer arithmetic. The supplied libraries require only Windows system DLLs.

```powershell
python -m pip install numpy
python research/20261210-five-halves/outer/replay.py --jobs 6
```

The replay regenerates the near-Bell checks and both induction-strip certificates in a temporary directory, then audits the regenerated records. A successful run ends with `PASS full clean replay at 51/20.` A six-worker run took approximately 13 minutes on the authors' machine. Keep the archive's directory structure so the verifier can find its dependencies.

## Rebuild the Windows libraries

With a 64-bit MinGW-w64 GCC toolchain, run from the same directory.

```powershell
g++ -std=c++17 -O3 -shared -static -s research/20261210-endpoint/quick/star.cpp -o research/20261210-endpoint/quick/star.dll
g++ -std=c++17 -O3 -shared -static -s -DCONDITIONAL_CAPS -DENTROPY_COUPLING research/20261210-endpoint/fastfront/fastfront.cpp -o research/20261210-endpoint/fastfront/fastfront_cond_entropy.dll
```
