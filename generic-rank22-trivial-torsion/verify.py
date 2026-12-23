"""Replay the five rank-22 family certificates without changing archived inputs."""
import argparse
from hashlib import sha256
import json
from math import gcd
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / "replay"))

from exact import RF, Poly, fmpq
from variants import parameters, sext_n, regular
from sections import make_points
from degreebank import coeff as j_model
from rankcert import rankcert

CASES = [(2, -4, 2048), (-2, -4, 2496), (2, -5, 3072),
         (-2, -5, 3456), (2, -6, 4224)]


def point_model(p, q, h, k):
    D = sext_n(p, q, h, k)
    s, R, t = (1+h*k)/(k-h), (h+k)/(k-h), (h*k-1)/(k-h)
    points, cubic = make_points(D, p, q, s, R, t)
    c = cubic(RF(0))
    a = (cubic(RF(1)) + cubic(RF(-1)) - 2*c)/2
    b = (cubic(RF(1)) - cubic(RF(-1)) - 2)/2
    return (a, b, c), points


def specialize(value, t):
    return RF(Poly(value.n(t)/value.d(t)))


def scalar(value):
    assert value.n.degree() <= 0 and value.d.degree() == 0
    return value.n[0]/value.d[0]


def digest(poly):
    return sha256(json.dumps([str(c) for c in poly],
                             separators=(",", ":")).encode()).hexdigest()


def verify(n, m, degree, full):
    original = json.loads((ROOT / "data" / f"variant-{n}-{m}.json").read_text())
    p, q, hs = parameters(max(abs(n), abs(m)))
    h, k = hs[n], hs[m]
    D = sext_n(p, q, h, k)
    assert len(set(map(str, D))) == 6 and all(x != 0 for x in D)
    for omitted in [(2, 3), (4, 5), (0,), (1,)]:
        assert regular([d for i, d in enumerate(D) if i not in omitted])
    T = RF([0, 1])
    assert 1+(p+1)**2 == ((T*T+1)/(2*T))**2

    j = j_model(D)
    assert max(j.n.degree(), j.d.degree()) == original["j_degree"] == degree
    assert digest(j.n) == original["j_num_sha256"]
    assert digest(j.d) == original["j_den_sha256"]

    if full:
        _, points = point_model(p, q, h, k)
        assert len(points) == 22

    for t, ell in [(2, 5), (3, 7)]:
        pp, qq, hh, kk = [specialize(x, fmpq(t)) for x in (p, q, h, k)]
        coeff, points = point_model(pp, qq, hh, kk)
        assert len(points) == 22
        cert = rankcert([scalar(x) for x in coeff],
                        [(scalar(x), scalar(y)) for x, y in points],
                        ell=ell, pmax=8000)
        assert cert["rank"] == 22 and cert["torsion_gcd"] == 1
        assert cert["ell_torsion_excluded"]
        orders = cert["torsion_orders"]
        for prime, _ in orders:
            assert gcd(*(order for q0, order in orders if q0 != prime)) % prime != 0
        print(f"G22-{degree}: T={t}, mod {ell}, rank 22, torsion gcd 1",
              flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--full", action="store_true",
                        help="also expand and check all generic ordinate identities")
    args = parser.parse_args()
    for n, m, degree in CASES:
        verify(n, m, degree, args.full)
    for _, _, a in CASES:
        assert a % 336 and a % 1344
        assert all(a % b for _, _, b in CASES if a != b)
    print("PASS: five generic rank >=22, trivial-torsion certificates")


if __name__ == "__main__":
    main()
