"""Run and cross-check the exact algebraic certificates (standard library only)."""
from pathlib import Path
from fractions import Fraction as F
import json
import os
import platform
import sys
import time

import certify_six_qubit_real_roots as roots
import verify_six_qubit_interval_exceptions as exceptions
import export_exact_intervals


def require(condition, message):
    if not condition:
        raise RuntimeError(message)


def check_special_parameters():
    # The manuscript treats the degree drop separately from open cells.
    q, c, b = roots.at_k(F(1, 2))
    require(roots.trim([16*x for x in q]) == [30, -161, -42, 104],
            "Incorrect half-parameter cubic")
    boxes = [(F(-1155, 1000), F(-1154, 1000)),
             (F(181, 1000), F(182, 1000)),
             (F(1376, 1000), F(1377, 1000))]
    seq = roots.sturm(roots.trim(q))
    got = []
    for left, right in boxes:
        require(roots.variation(seq, left)-roots.variation(seq, right) == 1,
                "Special cubic root count failed")
        got.append([roots.sign_interval(poly, left, right) for poly in
                    [c, b, roots.plus(c, b),
                     roots.plus(roots.scale(b, F(1, 4)), [0, 0]+c)]])
    require(got == [[1, -1, 1, 1], [1, -1, -1, -1], [1, -1, -1, 1]],
            "Special cubic physicality signs failed")
    expected = roots.scale(roots.mul(roots.mul([-1, 3], [-1, 1]),
                                    roots.mul([1, 1], [1, 1])), 3)
    require(roots.trim(roots.at_k(F(1))[0]) == expected,
            "Unit-parameter factorization failed")
    q2, c2, b2 = roots.at_k(F(2))
    require(q2[0] == 0 and c2[0] == 22 and b2[0] == -22,
            "Boundary root at k=2 failed")
    return {"half_parameter_cubic_root_counts": [1, 1, 1],
            "half_parameter_signs_c_b_cplusb_inner": got,
            "unit_parameter_factorization": True,
            "k_two_zero_root_has_scale_one": True}


def main():
    if not __debug__:
        raise RuntimeError("Do not run with -O: original verifier assertions are required")
    root = Path(__file__).resolve().parent
    os.chdir(root)
    out = root / "six_qubit_quartic_results"
    out.mkdir(exist_ok=True)
    start = time.perf_counter()
    roots.main()
    exceptions.main()
    a = json.loads((out / "exact_sturm_report.json").read_text())
    b = json.loads((out / "interval_exception_report.json").read_text())
    require([len(a[key]) for key in ["discriminant22", "A6", "B6", "C6", "inner4"]]
            == [0, 2, 0, 1, 0], "Projection root counts differ from Appendix B")
    require(len(a["P_equal_one_third_roots_above_1"]) == 0,
            "Unexpected secondary-branch purity crossing")
    require(len(a["Y_equal_seven_fourths_roots_above_1"]) == 3,
            "Unexpected objective projection count")
    expected_counts = [(1, 0), (1, 1), (1, 1), (1, 1), (1, 1), (1, 0), (1, 0)]
    require(len(a["cells"]) == len(expected_counts), "Unexpected projection cells")
    for cell, (positive, negative) in zip(a["cells"], expected_counts):
        require(cell["real_roots"] == 4, "Open cell does not have four real roots")
        signs = [row["sign"] for row in cell["physical"]]
        require((signs.count(1), signs.count(-1)) == (positive, negative),
                "Physical root counts differ from Appendix B")
    require(len(b["derivative"]) == 1, "Unexpected principal derivative event count")
    for group in ["derivative", "derivative_special"]:
        for event in b[group]:
            positive = [r for r in event["solutions"] if r["h"] > 0]
            require(len(positive) == 1 and positive[0].get("purity_derivative_negative") is True,
                    "Principal-branch monotonicity certificate failed")
    for group in ["Y_bound", "bounds_special"]:
        for event in b[group]:
            positive = [r for r in event["solutions"] if r["h"] > 0]
            require(len(positive) == 1 and positive[0].get("Y_less_7_over_4") is True,
                    "Secondary-branch objective certificate failed")
            if group == "bounds_special":
                require(positive[0].get("P_less_1_over_3") is True,
                        "Secondary-branch purity certificate failed")
    intervals = export_exact_intervals.main()
    derivative_boxes = intervals["purity_derivative"]["isolating_intervals"]
    require(sum(F(r["right"]) < 1 for r in derivative_boxes) == 1,
            "Incorrect number of derivative projection roots in (0,1)")
    special = check_special_parameters()
    summary = {
        "status": "passed", "python_version": platform.python_version(),
        "python_exact_checks_executed": True,
        "symbolic_resultants_regenerated_in_this_run": False,
        "scope": "Theorem 3 restricted symmetric four-amplitude paired six-qubit family",
        "arbitrary_six_qubit_global_optimality_proved": False,
        "formal_proof_assistant_verification": False,
        "elapsed_seconds": round(time.perf_counter()-start, 3),
        "special_parameter_checks": special,
    }
    (out / "verification_summary.json").write_text(
        json.dumps(summary, indent=2)+"\n", encoding="utf-8")
    print("ALL CHECKS PASSED", flush=True)
    print(json.dumps(summary, indent=2), flush=True)


if __name__ == "__main__":
    main()
