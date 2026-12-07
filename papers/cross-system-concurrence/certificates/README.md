# Six-qubit concurrence certificates

Exact algebraic verification code supporting **Theorem 4 and Appendix B** of
*Cross-System Pairwise Entanglement — Lower Bounds on I-Concurrence and
Trade-offs with Subsystem Purity*.

Earlier manuscript snapshots numbered this same result Theorems 3 and 5.

## Scope

The theorem concerns only normalized states of the form

    |Psi> = sum_{z in {0,1}^3} a_{|z|} |z>_A |z>_B,
    a_i >= 0,  a_0^2 + 3 a_1^2 + 3 a_2^2 + a_3^2 = 1.

The objective is the sum of the nine squared cross-system two-qubit
concurrences, at fixed subsystem purity. The code verifies the exact
algebraic root counts and sign checks used to select the maximizing branch
**within this family**. It does not prove optimality over arbitrary six-qubit
states. It is not a Lean or other proof-assistant verification of the entire
analytic proof. The analytic boundary and stationary-family exclusions remain
in the manuscript.

## Quick start: exact checks from supplied projection factors

Use **Python 3.9 or newer**. The Python checks use only the standard library;
NumPy, SciPy and SymPy are not required. Run from the repository root:

```sh
python run_checks.py
```

This runs the two original rational-arithmetic verifiers, checks the expected
root counts and certified signs, and writes reports under
`six_qubit_quartic_results/`. A successful run ends with
`ALL CHECKS PASSED`. See `verification_summary.json` for the most recent local
run and its measured runtime. The expected reports are provided separately as
`expected_exact_sturm_report.json` and `expected_interval_exception_report.json`.

**What this verifies:** given the supplied factor files and projection
polynomials, exact Sturm isolation and rational interval arithmetic verify the
root counts and physicality/sign conditions. It does not regenerate the
resultants. To reproduce that symbolic step as well, follow the next section.

## Regenerate the symbolic projection factors

Requires MATLAB with the Symbolic Math Toolbox. From the repository root run:

```matlab
certify_six_qubit_branch_projection
project_six_qubit_branch_bounds
project_six_qubit_main_monotonicity
```

Then rerun `python run_checks.py`. The first MATLAB script prints the six
projection resultant factorizations and special-parameter factorizations.
The next two scripts regenerate the three supplied `*_factors.txt` files.
Temporary `.mat` files are intermediate symbolic expressions, not input to the
Python checks. Reproducing all three scripts checks the provenance of the
projection factors; running Python alone checks the subsequent certificates.

## Arithmetic and outputs

The verification decisions use Python integers and `fractions.Fraction`, not
floating-point root estimates. Decimal numbers in the JSON reports are display
summaries of internally certified rational intervals. They must not be used as
exact interval endpoints. `export_exact_intervals.py` writes the rational
endpoints and root counts for the projection polynomials to
`six_qubit_quartic_results/exact_projection_intervals.json`.

The repository preserves the original verifier notation:

| Code | Manuscript Appendix B | Meaning |
| --- | --- | --- |
| `k` | `u` | symmetric-amplitude ratio |
| `h` | `v` | asymmetric-amplitude ratio |
| `z` | `s` | squared scale ratio, `s=-c/b` |
| `A6` | `g_6` | degree-six projection polynomial |
| `C6` | `j_6` | degree-six denominator projection polynomial |
| `R` | `R_b` | purity/objective denominator polynomial |
| `S` | `T_b` | objective numerator polynomial |
| `Pnum` | `W_b` | purity numerator polynomial |

See `PROOF_MAP.md` for the formula-to-code correspondence. Root signs and
interval inclusion must be interpreted with the strict physical conditions
`k>0`, `0<z<1`, and `h^2*z<k^2`.

## Reproducibility and citation

`source_manifest.json` records the original files and manuscript source hash.
`SHA256SUMS` records the files of this release. Verify these hashes with
`python verify_hashes.py`. `CITATION.cff` provides author and citation metadata.
When citing the code, identify the repository URL and exact commit or release.
No DOI has been assigned to this package.

For this release, all three MATLAB symbolic scripts were rerun and their
regenerated factor files matched the supplied exact polynomial coefficients.
The six projection factor sets are recorded in `symbolic_projection_factors.json`.
`verification_summary.json` records Python and MATLAB execution separately.

Only the code, mathematical input data and verification reports are included.
The manuscript, cover letter, exploratory searches and unrelated research files
are not included. No additional reuse license is selected in this package.
