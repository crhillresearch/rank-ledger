#!/usr/bin/env python3
"""Replay the seven C2 rank-12 certificates in an isolated scratch directory."""
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

import sympy as S

ROOT = Path(__file__).resolve().parent
PROOF = ROOT / "proof"


def read(path):
    return json.loads(path.read_text(encoding="utf-8-sig"))


def run(directory, script):
    print(f"Replaying {script}", flush=True)
    subprocess.run([sys.executable, str(directory / script)], cwd=directory, check=True)


def main():
    with tempfile.TemporaryDirectory(prefix="c2-rank12-") as tmp:
        scratch = Path(tmp)
        work = scratch / "proof"
        shutil.copytree(PROOF, work)

        run(work, "support_descent.py")
        run(work, "verify_parent_and_twist_rank.py")
        run(work, "split_bases.py")
        run(work, "split_twist_descent.py")
        bases = read(work / "split_bases.json")
        ranks = read(work / "split_twist_descent.json")
        assert len(bases) == len(ranks) == 5
        for base, rank in zip(bases, ranks):
            assert base["positive_rank"] and base["q"] == rank["q"]
            assert rank["ranks_upper"] == {"d": 2, "q": 1, "product": 0}

        # The original-character support calculation needs only the indexed
        # quartic candidates, which are preserved in the descended receipt.
        original = read(work / "conic_twist_descent.json")
        summary = read(work / "conic_twist_screen_summary.json")
        (work / "conic_twist_screen.json").write_text(
            json.dumps({"survivors": summary["survivors"]})
        )
        run(work, "conic_twist_descent.py")
        descended = read(work / "conic_twist_descent.json")
        for row, expected in zip(descended[:2], original[:2]):
            assert row["q"] == expected["q"]
            assert row["masks"] == expected["masks"]
            assert row["upper"] == {"q": 2, "product": 1}

        t, s = S.symbols("t s")
        source = read(work / "source-family.json")
        A, B = (S.sympify(source["a_invariants"][i]) for i in (1, 3))
        C = S.factor(A*A - 4*B)
        d = -33994575*t*t + 284943570*t + 171517921
        N, D = s*s-41108*s+250948995, s*s+33994575
        Au, Bu = S.cancel(A.subs(t, N/D)*D**4), S.cancel(B.subs(t, N/D)*D**8)
        (work / "conic_model.json").write_text(
            json.dumps({"A": str(Au), "B": str(Bu)})
        )
        run(work, "conic_bases.py")
        bases = read(work / "conic_bases.json")
        assert sorted(row["i"] for row in bases) == [0, 1]
        points = read(work / "conic_twist_sections.json")["hits"]
        for base in bases:
            i = base["i"]
            row = descended[i]
            q = S.sympify(row["q"])
            p = next(p for p in points if p["i"] == i and p["mask"] == 6)
            h, X, Y, M, n = map(S.sympify, (p[k] for k in ("h", "X", "Y", "M", "N")))
            assert S.cancel(X-h*M*M) == S.cancel(Y-h*M*n) == 0
            assert S.cancel(Y*Y-X*(X*X-2*A*q*X+C*q*q)) == 0
            for cls in (h, h*C, B):
                assert any(e % 2 for _, e in S.factor_list(cls, t)[1])
            assert S.cancel(q.subs(t, N/D)*D**2-S.sympify(row["D"])) == 0
            assert S.Poly(d*q*B*C, t).gcd(S.Poly(d*q*B*C, t).diff()).degree() == 0
            assert base["positive_rank"] and base["smooth_C2_seed"]

        for script in (
            "quadratic_norm_references.py",
            "product_norm_references.py",
            "quadratic_parity_classes.py",
            "quadratic_node_obstructions.py",
            "product_divisor_classes.py",
            "product_local_obstructions.py",
            "verify_second_descent.py",
        ):
            run(work, script)
        print("Certified seven genus-one bases of exact rank 12 and exact C2 torsion.")


if __name__ == "__main__":
    main()
