"""Run the source archive's integer graph tests and enclose the phase boundaries."""
from pathlib import Path
import subprocess
import sys


def main():
    verification = Path(__file__).resolve().parent / "verification"
    for file in ("low_graph.py", "high_graph.py", "high_graph_independent.py",
                 "high_crossings.py", "low_crossings.py"):
        subprocess.run([sys.executable, str(verification / file)], check=True)


if __name__ == "__main__":
    main()
