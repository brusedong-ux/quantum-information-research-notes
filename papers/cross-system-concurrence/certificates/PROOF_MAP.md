# Correspondence with Appendix B

The references below follow the current manuscript source, rather than a claim
that every analytic line is machine checked. Equation numbers can change when
the manuscript is revised; the mathematical descriptions and source labels are
also given.

| Manuscript step | Source label / equation | Files and checks |
| --- | --- | --- |
| Quartic stationary equation and two linear equations for the scale | `eq:C_Qu` (B30), `eq:six-proof-linear` (B28), `eq:six-proof-coefficients` (B29) | `Q,c,b` in the first MATLAB script and `at_k` / `expressions` in Python |
| Complete projection event list | `eq:six-proof-projections` (B36) | `certify_six_qubit_branch_projection.m`: resultants with the derivative, physical boundaries, denominator and h=0; include the quartic leading coefficient |
| No other positive projection roots | text after (B36) | `certify_six_qubit_real_roots.py`: Sturm isolation of the degree-22 factor, A6, B6, C6 and inner4 |
| Physical root counts in open cells | `eq:six-proof-signs` (B39), `eq:six-proof-counts` (B40) | `physical_roots`: exact signs of c, b, c+b, k^2*b+h^2*c; `run_checks.py` verifies expected counts |
| Positive algebraic projection exceptions | text before (B39) | `verify_six_qubit_interval_exceptions.py`: uniform bracketing of all roots and either linear equation, including possible b=0 exceptions |
| Degree drop at u=1/2 and exclusions at u=1,2 | preceding subsection | Original scripts handle the derivative check at 1/2 and boundary exclusion at 2; `run_checks.py` additionally checks the explicit cubic intervals and physical signs at 1/2, and exact factor identities at 1 and 2 |
| Secondary-branch bounds P<1/3 and y<7/4 | `eq:six-proof-bound-resultants` (B43) | `project_six_qubit_branch_bounds.m` generates factors; Python counts roots for k>1 and tests candidate crossings and denominator exceptions |
| Principal-branch strict purity monotonicity | final subsection | `project_six_qubit_main_monotonicity.m` forms the derivative resultant; the interval verifier checks the positive physical root at the degree-44 event, k=1/2 and the relevant A6 root |

The exact decisions are made before conversion to decimal report values.
The open-cell samples represent projection cells, not a numerical grid.
Their extension to each entire cell uses the analytic fact that root count and
strict signs cannot change away from the complete projection event set.

## Inputs and remaining analytic work

The package checks the algebraic certificates that support the manuscript's
analytic argument. It does not encode the full proofs of boundary exclusion,
stationarity reduction, ordering, compactness, continuity or coverage. Those
steps must be read and checked in Appendix B. The entire theorem should not be
described as checked by a formal proof assistant.

The supplied projection factor files are inputs to the standard-library Python
run. Their exact symbolic derivation is independently reproducible with the
three supplied MATLAB scripts. `verification_summary.json` distinguishes these
two execution stages and records which were actually run for this release.
