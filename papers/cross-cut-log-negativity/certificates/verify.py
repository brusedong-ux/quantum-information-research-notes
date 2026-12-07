"""Replay the scalar certificates for the logarithmic-negativity manuscript."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile


ROOT = Path(__file__).resolve().parent
PYTHON = [sys.executable, "-E", "-B"]
PROJECTION = "proofs/matching/theorem3-projection-20261206.py"
PYTHON_CHECKS = (
    "proofs/focal/20261207-cover-small-bases.py",
    "proofs/four-qubit/20261207-high-obstruction.py",
    "proofs/matching/theorem3_low_transfer.py",
    "proofs/matching/theorem3_middle_edge_cost.py",
    "proofs/matching/theorem3_adjacent_cost.py",
    "proofs/mixed-state/20261207-check-mixed-obstruction.py",
)
CPP_CHECKS = (
    ("proofs/four-qubit/20261207-cross-row.cpp", "37", "16"),
    ("proofs/four-qubit/20261207-high-witness.cpp", "1257", "512"),
    ("proofs/mixed-state/20261207-matching-linear.cpp", "9", "10"),
    ("proofs/mixed-state/20261207-four-mixed-power.cpp", "653", "256"),
)


def verify_hashes():
    for line in (ROOT / "SHA256SUMS.txt").read_text(encoding="utf-8").splitlines():
        digest, name = line.split("  ", 1)
        if hashlib.sha256((ROOT / name).read_bytes()).hexdigest() != digest:
            raise ValueError(f"SHA-256 mismatch for {name}")
    print("PASS SHA-256 manifest", flush=True)


def run(command):
    print("Running", " ".join(str(item) for item in command), flush=True)
    subprocess.run(command, cwd=ROOT, check=True)


def verify_band(bounds):
    start, stop = bounds
    command = PYTHON + [PROJECTION, "399/100", "--band", str(start), str(stop)]
    result = subprocess.run(command, cwd=ROOT, check=True, stdout=subprocess.PIPE, text=True)
    print(result.stdout.rstrip(), flush=True)
    match = re.fullmatch(
        rf"PASS p=399/100, q_slabs={start}:{stop}, boxes=(\d+), maximum_depth=(\d+)",
        result.stdout.strip(),
    )
    if not match:
        raise RuntimeError(f"Unexpected verification output for slabs {start}:{stop}")
    return int(match[1]), int(match[2])


def verify_projection(jobs):
    if jobs == 1:
        results = [verify_band((0, 256))]
    else:
        bands = [(start, start + 16) for start in range(0, 256, 16)]
        with ThreadPoolExecutor(max_workers=jobs) as pool:
            results = list(pool.map(verify_band, bands))
    boxes = sum(count for count, _ in results)
    depth = max(value for _, value in results)
    if (boxes, depth) != (67947, 31):
        raise RuntimeError(f"Unexpected full-cover counts: {boxes} boxes, depth {depth}")
    print(f"PASS all 256 projection slabs, {boxes} terminal boxes, maximum depth {depth}", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=int, default=1, choices=range(1, 17),
                        help="number of processes used for the long projection check (default 1)")
    args = parser.parse_args()
    if sys.version_info < (3, 10) or sys.flags.optimize:
        parser.error("Use Python 3.10 or newer with assertions enabled.")
    verify_hashes()
    verify_projection(args.jobs)
    for source in PYTHON_CHECKS:
        run(PYTHON + [source])
    flags = ["-std=c++17", "-O2", "-ftrapv"]
    if os.name == "nt":
        flags.append("-static")
    with tempfile.TemporaryDirectory(prefix="log-negativity-") as tmp:
        for source, num, den in CPP_CHECKS:
            binary = Path(tmp) / (Path(source).stem + (".exe" if os.name == "nt" else ""))
            run(["g++", *flags, source, "-o", str(binary)])
            run([str(binary), num, den])
    print("PASS all manuscript scalar certificates", flush=True)


if __name__ == "__main__":
    main()
