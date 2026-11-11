#!/usr/bin/env python3
"""Exact K3-fibration non-equivalence test using two height-pairing lattices.

Uses only Python's standard library and two locally stored full-rank height
matrices, and the SHA-256-pinned Hill parent-rank17.json.
The Elkies matrix comes from arXiv:2608.25406v1, section 2.1, page 4.

It does NOT prove the two unmarked K3 surfaces differ, nor that a quadratic
base change cannot become isomorphic to a base change of the other fibration.
"""
from fractions import Fraction
from math import isqrt
from pathlib import Path
import json

import hashlib

BASE = Path(__file__).resolve().parent
PARENT_SHA256 = "18d5ef159dd44621a520a5095ffc4ea27e5ea2cc0a97d7e0bb7e7dc100ea7db3"

def det_bareiss(matrix):
    a = [row[:] for row in matrix]
    n = len(a)
    if n == 1:
        return a[0][0]
    last, sign = 1, 1
    for k in range(n-1):
        if a[k][k] == 0:
            j = next((j for j in range(k+1, n) if a[j][k]), None)
            if j is None:
                return 0
            a[k], a[j] = a[j], a[k]
            sign = -sign
        pivot = a[k][k]
        for i in range(k+1, n):
            for j in range(k+1, n):
                numerator = a[i][j]*pivot - a[i][k]*a[k][j]
                quotient, remainder = divmod(numerator, last)
                assert remainder == 0
                a[i][j] = quotient
            a[i][k] = 0
        last = pivot
    return sign*a[-1][-1]




ELKIES_MATRIX_PATH = BASE / 'data' / 'ELKIES_2026_GRAM.json'


def is_square_rational(q):
    assert isinstance(q, Fraction)
    return isqrt(q.numerator) ** 2 == q.numerator and isqrt(q.denominator) ** 2 == q.denominator


def main():
    comparison = json.loads(ELKIES_MATRIX_PATH.read_text(encoding='utf-8'))
    E = comparison['height_matrix']
    assert len(E) == 17 and all(len(row) == 17 for row in E)
    assert all(E[i][j] == E[j][i] for i in range(17) for j in range(17))
    detE = det_bareiss(E)
    assert detE == comparison['expected_determinant'] == 948

    source = (BASE / 'data' / 'parent-rank17.json').read_bytes()
    assert hashlib.sha256(source).hexdigest() == PARENT_SHA256
    parent = json.loads(source)
    H = [[int(x) for x in row] for row in parent['exact_generic_section_basis']['height_matrix']]
    assert len(H) == 17 and all(len(row) == 17 for row in H)
    assert all(H[i][j] == H[j][i] for i in range(17) for j in range(17))
    detH = det_bareiss(H)
    assert detH == int(parent['exact_generic_section_basis']['height_determinant']) == 1152
    print('Hill matrix matches the SHA-256-verified parent JSON: PASS')

    ratio = Fraction(detH, detE)
    assert ratio == Fraction(96, 79)
    assert not is_square_rational(ratio)

    print(f'Elkies 2026 published 17-section Gram determinant: {detE}')
    print(f'Hill pinned 17-section Gram determinant: {detH}')
    print(f'Determinant quotient (Hill / Elkies): {ratio}')
    print('Non-square quotient: CONFIRMED by exact integer arithmetic')
    print('CONCLUSION (subject to the standard rank-17 K3 bound):')
    print('The two elliptic fibrations cannot be isomorphic over Q(t) after a')
    print('fractional-linear change of base parameter and elliptic-curve isomorphism.')
    print('SCOPE: This does NOT classify underlying K3 surfaces or rank-18 pullbacks.')


if __name__ == '__main__':
    main()
