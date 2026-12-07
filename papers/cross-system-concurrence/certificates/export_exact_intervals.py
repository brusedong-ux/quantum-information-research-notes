"""Export exact rational projection-root intervals using the original isolator."""
import ast
import inspect
import json
from pathlib import Path

import certify_six_qubit_real_roots as core


def projection_polynomials():
    tree = ast.parse(inspect.getsource(core.main))
    assignment = next(
        node for node in ast.walk(tree)
        if isinstance(node, ast.Assign)
        and any(isinstance(t, ast.Name) and t.id == "polynomials"
                for t in node.targets)
    )
    return ast.literal_eval(assignment.value)


def main():
    root = Path(__file__).resolve().parent
    polynomials = projection_polynomials()
    intervals = {}
    for name in ("P_equal_one_third", "Y_equal_seven_fourths", "purity_derivative"):
        factors = [core.parse(line) for line in
                   (root / (name + "_factors.txt")).read_text().splitlines()
                   if "k" in line]
        polynomials[name] = max(factors, key=len)
    for name, polynomial in polynomials.items():
        lo = core.F(1) if name in ("P_equal_one_third", "Y_equal_seven_fourths") else core.F(0)
        roots = core.isolate(polynomial, lo=lo, width=core.F(1, 10**18))
        intervals[name] = {
            "domain": "k > " + str(lo),
            "coefficients_ascending": polynomial,
            "root_count": len(roots),
            "isolating_intervals": [
                {"left": str(a), "right": str(b)} for a, b in roots
            ],
        }
    output = root / "six_qubit_quartic_results"
    output.mkdir(exist_ok=True)
    (output / "exact_projection_intervals.json").write_text(
        json.dumps(intervals, indent=2) + "\n", encoding="utf-8")
    print("Exact projection intervals exported", flush=True)
    return intervals


if __name__ == "__main__":
    main()
