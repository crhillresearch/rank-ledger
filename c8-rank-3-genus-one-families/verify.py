"""Replay the exact lower and upper rank certificates from this directory."""
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parent

if __name__ == "__main__":
    for script in ("lower_bounds.py", "upper_bounds.py"):
        subprocess.run([sys.executable, "-B", str(ROOT / "replay" / script)],
                       cwd=ROOT, check=True)
    print("PASS: three genus-one families of exact rank 3 with exact C8 torsion")
