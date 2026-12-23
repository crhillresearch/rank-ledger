"""Replay the two-isogeny rank bounds for the three parameter fields."""
from fractions import Fraction as F
from math import prod
from pathlib import Path
import json
import sympy as S

from descent import v, A, B, branch, key, mul, sf, sqrt, evalp, local

DATA = Path(__file__).resolve().parents[1] / "data"


def read(name):
    return json.loads((DATA / name).read_text())


def replay_side(a, b, factors, candidates, receipt):
    remaining = set(candidates)
    assert len(remaining) == receipt.get("branch_count", receipt.get("initial"))
    for mask, constant, certificate in receipt["obstructions"]:
        remaining.remove((mask, constant))
        t = F(certificate[0])
        h = constant * prod(evalp(f, t) for i, f in enumerate(factors)
                            if mask >> i & 1)
        av, bv = evalp(a, t), evalp(b, t)
        assert h and bv and av*av != 4*bv
        if certificate[1] == "real":
            assert h < 0 and bv/h < 0 and (av <= 0 or av*av < 4*bv)
        else:
            assert not local(h, av, bv, *certificate[1:])
    assert remaining == {tuple(row) for row in receipt["remaining"]}
    return len(remaining)


def rank_upper(counts):
    # The product of the two Kummer image sizes is 2^(rank+2).
    return prod(counts).bit_length() - 3


def check_ab():
    receipts = {(tuple(map(F, r["roots"])), r["c"]): r
                for r in read("character-descent.json")}
    for label, family in zip(("A", "B"), read("families-ab.json")):
        gens = [key(S.sympify(section["d"])) for section in family["formulas"]]
        chars = {((), 1)}
        for gen in gens:
            chars |= {mul(gen, k) for k in chars}
        assert len(chars) == 8
        chars.remove(((), 1))
        total = 0
        for char in sorted(chars):
            receipt = receipts[char]
            counts = []
            for dual, side in enumerate(receipt["sides"]):
                a, b, D, factors, candidates = branch(char, dual)
                counts.append(replay_side(a*D, b*D*D, factors, candidates, side))
            upper = rank_upper(counts)
            assert upper == receipt["upper"]
            total += upper
        assert total == 3
        print(f"Family {label}: seven nontrivial characters, rank upper bound {total}",
              flush=True)


def product_candidates(a0, b0, D, s):
    a = S.Poly(a0*D, s)
    b = S.Poly(b0*D*D, s)
    factors = [f.monic() for f, _ in b.factor_list()[1]]
    roots = [F(65, 81)]
    if S.rem(D, 16-7*s, s) == 0:
        roots.append(F(16, 7))
    rules = []
    for r in roots:
        assert evalp(S.Poly(b0, s), r) != 0
        du = evalp(S.Poly(S.diff(D, s), s), r)
        a1 = evalp(S.Poly(a0, s), r)*du
        b2 = evalp(S.Poly(b0, s), r)*du*du
        delta = sqrt(a1*a1-4*b2)
        odd = [] if delta is None else [(-a1+delta)/2, (-a1-delta)/2]
        rules.append((r, [1, b2], odd))
    candidates = []
    for mask in range(1 << len(factors)):
        options = None
        for r, even, odd in rules:
            i0 = next(i for i, f in enumerate(factors) if evalp(f, r) == 0)
            unit = prod(evalp(f, r) for i, f in enumerate(factors)
                        if mask >> i & 1 and i != i0)
            allowed = {sf(F(z)/unit) for z in (odd if mask >> i0 & 1 else even)}
            options = allowed if options is None else options & allowed
            if not options:
                break
        candidates.extend((mask, c) for c in sorted(options or []))
    return a, b, factors, candidates


def check_c():
    s = S.Symbol("s")
    a0 = 2*(s*s+2*s-1)
    b0 = (s-1)**4
    dual_b = S.expand(a0*a0-4*b0)
    assert S.expand(dual_b - 16*s*s*(2*s-1)) == 0
    expected = [81*s-65, s*(81*s-65), (81*s-65)*(16-7*s),
                s*(81*s-65)*(16-7*s)]
    for D, receipt in zip(expected, read("product-descent.json"), strict=True):
        assert S.expand(D-S.sympify(receipt["D"])) == 0
        counts = []
        for (a, b), side in zip([(a0,b0), (-2*a0,dual_b)], receipt["sides"], strict=True):
            aa, bb, factors, candidates = product_candidates(a, b, D, s)
            assert [str(f.as_expr()) for f in factors] == side["factors"]
            counts.append(replay_side(aa, bb, factors, candidates, side))
        assert rank_upper(counts) == receipt["rank_upper"] == 0
        print(f"Family C: product twist {S.factor(D)} has rank zero", flush=True)


if __name__ == "__main__":
    check_ab()
    check_c()
    print("PASS: all character rank upper bounds")
