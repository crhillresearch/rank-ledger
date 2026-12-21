"""Exact two-sided 3-isogeny descent for the degree-four order-nine example.
Run with SageMath's Python. Details are in descent9.md.
"""
from sage.all import EllipticCurve, QQ, QuadraticField, PolynomialRing, GF, matrix

K = QuadraticField(-3, 'u')
u = K.gen()
w = (u-1)/2
R = PolynomialRing(K, 'z')
z = R.gen()
N = -(z**12-18*z**10+62*z**9-111*z**8+108*z**7-24*z**6
      -84*z**5+132*z**4-102*z**3+48*z**2-12*z+1)
D = z*(z-1)*(z**3-2*z**2+2*z-2)*(z**3+z**2-z+1)*(2*z**3-4*z**2+4*z-1)
H = N**3-27*D**3
L = [z-1, z, z**3-2*z**2+2*z-2, z**3-2*z**2+2*z-QQ(1)/2, z**3+z**2-z+1]
M = [z-(1+u)/2, z**3+(3*u-1)/2*z**2-(3*u+5)/2*z+1]

def conjugate(f):
    return R([a.conjugate() for a in f])

def rank_rows(basis, target, dual=False):
    """Evaluate cubic characters after lifting simple roots by Hensel."""
    rows = []
    for p in ([7] if dual else [13,19]):
        k = GF(p)
        rt = k(-3).sqrt()
        omega = (rt-1)/2
        chars = [1, omega, omega*omega]
        assert len(set(chars)) == 3
        def red(f):
            return PolynomialRing(k,'z')([k(a[0])+rt*k(a[1]) for a in R(f).list()])
        b = red(target)
        assert b.degree() == target.degree() and not b.gcd(b.derivative()).degree()
        c0 = [red(f) for f in basis]
        c1 = [red(conjugate(f)) for f in basis]
        initial = [0]*len(basis) if dual else None
        for v in sorted(b.roots(multiplicities=False),key=int):
            vals = [f(v)/g(v) if dual else f(v) for f,g in zip(c0,c1)]
            assert 0 not in vals
            logs = [chars.index(y**((p-1)//3)) for y in vals]
            if initial is None:
                initial = logs
            row = [(y-x)%3 for x,y in zip(initial,logs)]
            if matrix(GF(3), rows+[row]).rank() > len(rows):
                rows.append(row)
                print("p, residue, row", p, v, row)
    return matrix(GF(3),rows)

def check():
    s = (z**3-2*z**2-z+1)/(3*z*(z-1))
    t = -z*(z**3-2*z**2+2*z-2)/(2*z**3-4*z**2+4*z-1)
    assert N/D == (t**3-3*t**2+1)/(t**2-t)
    assert N/D == -(3*s**4+8*s**3+6*s**2+6*s+1)/(2*s**3+2*s**2+2*s+1)
    assert N.gcd(D) == 1 and D == 2*L[0]*L[1]*L[2]*L[3]*L[4]
    assert N-3*w*D == -(M[0]*M[1])**3
    assert all(f.is_irreducible() for f in L+M+[N-3*D])
    Hred = H//H.gcd(H.derivative())
    assert Hred.degree() == 20 and Hred % (z*z-z+1) == 0
    assert rank_rows(L,Hred).rank() == 3
    assert rank_rows(M,D,True).rank() == 2
    # Verify the Velu quotient and the dual flex in a separate variable.
    F = PolynomialRing(K,'a').fraction_field()
    a = F.gen()
    E = EllipticCurve(F,[a,0,1,0,0])
    P = E(0,0)
    assert (3*P).is_zero()
    P.set_order(3)
    phi = E.isogeny(P)
    target = EllipticCurve(F,[a,0,1,-5*a,-(a**3+7)])
    assert phi.codomain() == target
    h = u*(a**3-27)/18
    X = -a*a/3
    flex = target(X,h-(a*X+1)/2)
    assert not flex.is_zero() and (3*flex).is_zero()
    assert phi.dual()(flex).is_zero()
    B = PolynomialRing(F, ['X','Y'])
    X,Y = B.gens()
    U = X+a*a/3
    V = Y+(a*X+1)/2-h+u*a*U/2
    assert V**2-u*a*U*V+2*h*V-U**3 == Y**2+a*X*Y+Y-X**3+5*a*X+a**3+7
    assert target.discriminant() == (a**3-27)**3
    # Q-fiber bound for torsion. This check does not assume injectivity on the free part.
    F0 = EllipticCurve(QQ,[-QQ(57)/308,0,1,0,0])
    assert F0.discriminant().valuation(5) == 0
    assert F0.change_ring(GF(5)).cardinality() == 9
    print("Two descent dimensions at most 2 and 0. The rank is one by the exhibited section.")

if __name__ == "__main__":
    check()
