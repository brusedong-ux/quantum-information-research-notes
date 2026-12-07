"""Verify release inputs without requiring external packages."""
from pathlib import Path
import hashlib


def main():
    root = Path(__file__).resolve().parent
    lines = (root / "SHA256SUMS").read_text(encoding="utf-8").splitlines()
    for line in lines:
        expected, name = line.split("  ", 1)
        actual = hashlib.sha256((root / name).read_bytes()).hexdigest()
        if actual != expected:
            raise RuntimeError("Hash mismatch: " + name)
    print("All", len(lines), "release file hashes match")


if __name__ == "__main__":
    main()
