"""Replay the construction and rank certificate with SageMath's Python."""
from pathlib import Path
import subprocess
import sys

from sage.all import EllipticCurve, GF, QQ

ROOT = Path(__file__).resolve().parent


def main():
    for script in ("triangle9.py", "nine.py", "descent9.py"):
        subprocess.run([sys.executable, str(ROOT / "proof" / script)], check=True)

    curve = EllipticCurve(QQ, [-QQ(57) / 308, 0, 1, 0, 0])
    section = curve(-QQ(924) / 1369, -QQ(23716) / 50653)
    torsion = curve(QQ(7) / 11, -QQ(49) / 44)
    assert curve.discriminant().valuation(5) == 0
    assert curve.change_ring(GF(5)).cardinality() == 9
    assert (9 * torsion).is_zero() and not (3 * torsion).is_zero()
    assert not (9 * section).is_zero()
    print("Specialization at z=2: exact C9 torsion and an infinite-order point.")
    print("Verified exact generic rank one and C9 torsion.")


if __name__ == "__main__":
    main()
