#!/usr/bin/env python3
"""Exact replay of the rational C2 family of generic rank eleven."""
import json
from math import gcd
from pathlib import Path

import sympy as S

DATA = Path(__file__).resolve().parent / "data"
t, s = S.symbols("t s")


def read(name):
    return json.loads((DATA / name).read_text())


def reduce_rational(value, p):
    value = S.Rational(value)
    return int(value.p) * pow(int(value.q), -1, p) % p


def count(a, b, p):
    return p + 1 + sum(
        0 if z == 0 else 1 if pow(z, (p-1)//2, p) == 1 else -1
        for x in range(p) for z in [x*(x*x+a*x+b) % p]
    )


def add(P, Q, a, b, p):
    if P is None:
        return Q
    if Q is None:
        return P
    x, y = P
    u, v = Q
    if x == u and (y+v) % p == 0:
        return None
    slope = ((3*x*x+2*a*x+b)*pow(2*y % p, -1, p)
             if P == Q else (v-y)*pow((u-x) % p, -1, p)) % p
    z = (slope*slope-a-x-u) % p
    return z, (slope*(x-z)-y) % p


def multiply(P, n, a, b, p):
    Q = None
    while n:
        if n & 1:
            Q = add(Q, P, a, b, p)
        P = add(P, P, a, b, p)
        n //= 2
    return Q


def square(value):
    return all(
        c > 0 and S.sqrt(c).is_Rational and all(e % 2 == 0 for _, e in factors)
        for part in S.fraction(S.cancel(value))
        for c, factors in [S.factor_list(part, t)]
    )


def modpoly(expr, p):
    return S.Poly.from_dict(
        {monomial: reduce_rational(c, p) for monomial, c in S.Poly(expr, t).terms()},
        t, modulus=p
    )


def verify_parent(A, B, C, points):
    cert = read("parent-certificate.json")
    assert len(points) == 9 and cert["t"] == 2 and cert["ell"] == 3
    assert all(S.expand(y*y-x*(x*x+A*x+B)) == 0 for x, y in points)
    rows = []
    for p, order, expected in cert["rows"]:
        a, b = [reduce_rational(z.subs(t, 2), p) for z in (A, B)]
        assert S.isprime(p) and b*(a*a-4*b) % p and count(a, b, p) == order
        assert order % 3 == 0 and order % 9 != 0
        projected = [
            multiply(tuple(reduce_rational(z.subs(t, 2), p) for z in P),
                     order//3, a, b, p) for P in points
        ]
        generator = next(P for P in projected if P is not None)
        logs = {multiply(generator, i, a, b, p): i for i in range(3)}
        row = [logs[P] for P in projected]
        assert row == expected or [2*x % 3 for x in row] == expected
        rows.append(row)
    assert any(int(S.Matrix([rows[i] for i in range(len(rows)) if i != j]).det()) % 3
               for j in range(len(rows)))
    torsion_bound = 0
    for p, order in cert["torsion_orders"]:
        a, b = [reduce_rational(z.subs(t, 2), p) for z in (A, B)]
        assert S.isprime(p) and b*(a*a-4*b) % p and count(a, b, p) == order
        torsion_bound = gcd(torsion_bound, order)
    assert torsion_bound == 2

    # Resolve eight I2 nodes in the reduction of the K3 surface.
    p = 83
    a, b, c = [modpoly(z, p) for z in (A, B, C)]
    assert [z.degree() for z in (a, b, c)] == [4, 8, 8]
    f = b*c
    assert f.gcd(f.diff()).degree() == 0 and len(S.ground_roots(b)) == 8
    surface_count = sum(count(int(a.eval(i)), int(b.eval(i)), p) for i in range(p))
    surface_count += count(int(a.LC()), int(b.LC()), p) + 8*p
    assert surface_count == 8320
    assert surface_count-p*p-1 == 1430 < 18*p
    print("Parent rank exactly nine: point equations, independence, torsion, and K3 count.")


def verify_twist(A, B, C, d, certificate):
    assert not square(B) and not square(C)
    classes, points = [C], []
    for row in certificate["sections"]:
        h, R, n = [S.sympify(row[key]) for key in ("h", "R", "n")]
        assert S.cancel(n*n-h*R*R+2*A*R-C/h) == 0
        ratio = S.cancel(R/d)
        assert ratio.is_Rational and ratio > 0 and S.sqrt(ratio).is_Rational
        M, N = S.sqrt(ratio)*d, d*n
        X, Y = S.cancel(h*M*M), S.cancel(h*M*N)
        assert S.cancel(Y*Y-X*(X*X-2*A*d*X+C*d*d)) == 0
        x = S.cancel((X-2*A*d+C*d*d/X)/4)
        y = S.cancel(Y*(1-C*d*d/X**2)/8)
        assert S.cancel(y*y-x*(x*x+A*d*x+B*d*d)) == 0
        classes.append(h)
        points.append((x, y))
    assert len(points) == 2
    for mask in range(1, 1 << len(classes)):
        assert not square(S.prod(h for i, h in enumerate(classes) if mask >> i & 1))
    print("Two independent twist directions: exact norm and isogeny identities.")
    return points


def verify_support(A, B, C, d):
    """Bound the two isogeny images by necessary residue conditions."""
    cert = read("support-certificate.json")
    B_roots = list(map(S.Rational, ("-5/24", "-105/134", "-37/67", "23/3",
                                    "-1/4", "-63/353", "-84/149", "3/23")))
    C_roots = list(map(S.Rational, ("-31/115", "-55/139", "-55/219", "-439/795")))
    H = S.Poly(C, t).monic().as_expr()/S.prod(t-r for r in C_roots)
    H = S.cancel(H)
    assert S.cancel(B/S.prod(t-r for r in B_roots)) == S.Poly(B, t).LC()
    assert S.Poly(H, t).degree() == 4 and modpoly(H, 97).is_irreducible
    alive = [list(range(512)), list(range(64))]
    for p in cert["primes"]:
        assert S.isprime(p) and p > 2
        a, b, c, twist = [modpoly(z, p) for z in (A, B, C, d)]
        assert [z.degree() for z in (a, b, c, twist)] == [4, 8, 8, 2]
        f = b*c*twist
        assert f.gcd(f.diff()).degree() == 0
        roots = sorted(int(r) % p for r in S.ground_roots(twist))
        assert len(roots) == 2
        squares = {i*i % p for i in range(1, p)}
        nonsquare = next(i for i in range(2, p) if i not in squares)

        def character(value):
            value = int(value) % p
            assert value != 0
            return int(value not in squares)

        def residue_bits(gens, place):
            return sum(character(place.resultant(g)) << i for i, g in enumerate(gens))

        for dual in (0, 1):
            generators = [modpoly(t-r, p) for r in (C_roots if dual else B_roots)]
            if dual:
                generators.append(modpoly(H, p))
            generators.append(twist.monic())
            opposite = [modpoly(t-r, p) for r in (B_roots if dual else C_roots)]
            anchor = residue_bits(generators, opposite[0])
            other = opposite[1:]
            if not dual:
                other += [g.monic() for g, _ in modpoly(H, p).factor_list()[1]]
            constraints = [residue_bits(generators, g) ^ (anchor if g.degree() % 2 else 0)
                           for g in other]
            twist_bit = len(generators)-1
            local_tests = []
            for root in roots:
                linear = modpoly(t-root, p)
                unit = int(twist.exquo(linear).eval(root)) % p
                a1 = int((-2*a if dual else a).eval(root))*unit % p
                b2 = int((c if dual else b).eval(root))*unit*unit % p
                bits = anchor ^ sum(
                    character((g.exquo(linear) if i == twist_bit else g).eval(root)) << i
                    for i, g in enumerate(generators)
                )
                allowed = set()
                for sign, u in enumerate((1, nonsquare)):
                    if u in squares or b2*pow(u, -1, p) % p in squares:
                        allowed.add((0, sign))
                    if any((u*z*z+a1*z+b2*pow(u, -1, p)) % p == 0 for z in squares):
                        allowed.add((1, sign))
                local_tests.append((bits, allowed))
            alive[dual] = [
                m for m in alive[dual]
                if all((m & row).bit_count() % 2 == 0 for row in constraints)
                and all(((m >> twist_bit) & 1, (m & bits).bit_count() % 2) in allowed
                        for bits, allowed in local_tests)
            ]
    assert len(cert["primes"]) == 30
    assert alive == cert["survivors"] == [[0,255], [0,5,10,15,16,21,26,31]]
    print("Twist rank exactly two: support descent leaves image sizes 2 and 8.")


def main():
    source = read("parent-model.json")
    A, B = [S.sympify(source["a_invariants"][i]) for i in (1, 3)]
    C = S.expand(A*A-4*B)
    points = [tuple(S.sympify(row[k]) for k in ("x", "y")) for row in source["sections"]]
    cert = read("twist-certificate.json")
    d = sum(v*t**i for i, v in enumerate(cert["d"]))
    assert S.Poly(d, t).is_irreducible
    f = S.Poly(B*C*d, t)
    assert f.gcd(f.diff()).degree() == 0
    assert S.Poly(A, t).degree() == 4 and S.Poly(B, t).degree() == S.Poly(C, t).degree() == 8
    verify_parent(A, B, C, points)
    new_points = verify_twist(A, B, C, d, cert)
    verify_support(A, B, C, d)

    model = read("family-model.json")
    N, D = [S.sympify(model[k]) for k in ("N", "D")]
    V = S.sympify(model["V"], locals={"N": N, "D": D, "s": s})
    T = N/D
    assert S.Poly(N, s).gcd(S.Poly(D, s)).degree() == 0
    assert S.cancel(d.subs(t, T)*D**2-V**2) == 0
    assert S.cancel((V/D-20554)/(T-1)-s) == 0
    A_s = S.cancel(A.subs(t, T)*D**4)
    B_s = S.cancel(B.subs(t, T)*D**8)
    assert S.Poly(A_s, s).degree() == 8 and S.Poly(B_s, s).degree() == 16
    for x, y in points:
        X = S.cancel(D**4*x.subs(t, T))
        Y = S.cancel(D**6*y.subs(t, T))
        assert S.cancel(Y*Y-X*(X*X+A_s*X+B_s)) == 0
    for x, y in new_points:
        X = S.cancel(D**4*(x/d).subs(t, T))
        Y = S.cancel(D**7*(y/d).subs(t, T)/V)
        assert S.cancel(Y*Y-X*(X*X+A_s*X+B_s)) == 0

    # The split seed supplies a torsion bound for the curve and its dual twist.
    assert d.subs(t, 1) == 20554**2
    assert S.cancel(T.subs(s, S.Rational(250948995-33994575, 41108))) == 1
    for delta in (S.Integer(1), d.subs(t, 1)):
        for a, b in ((A*delta, B*delta**2), (-2*A*delta, C*delta**2)):
            bound = 0
            for p, order in cert["split_fiber_orders"]:
                aa, bb = [reduce_rational(z.subs(t, 1), p) for z in (a, b)]
                assert S.isprime(p) and bb*(aa*aa-4*bb) % p
                assert count(aa, bb, p) == order
                bound = gcd(bound, order)
            assert bound == 2
    j = S.cancel(256*(A*A-3*B)**3/(B*B*C))
    assert S.diff(j, t) != 0
    print("Rational parametrization and all eleven section equations verified.")
    print("Certified exact generic rank 11 and exact C2 torsion over Q(s).")


if __name__ == "__main__":
    main()
