"""Run the finite scalar verifications with assertions enabled."""
from pathlib import Path
import subprocess, sys
folder = Path(__file__).resolve().parent
if not __debug__:
    raise SystemExit("Python assertions must be enabled")
for name in ['leaf-holevo-forest-20261212.py', 'degree-two-bell-entropy-20261212.py', 'pseudoforest-ordinary-20261212.py', 'single-edge-29-sharp-20261212.py', 'leaf-holevo-concurrence-20261212.py', 'joint-arm-83-20261212.py', 'price-83-20261212.py', 'single-edge-83-20261212.py', 'all-cuts-83-20261212.py']:
    print(name,flush=True)
    subprocess.run([sys.executable, "-E", "-s", "-S", "-B", str(folder/name)], check=True, cwd=folder)
