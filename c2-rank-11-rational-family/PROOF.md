# Proof notes for a rational C2 family of exact generic rank 11

C. R. Hill — December 19, 2026

## The statement

Let E be the Elkies–Klagsbrun K3 family at moduli parameter 11/5,
written over Q(t) as

```
E: y² = x(x² + A(t)x + B(t)),
C(t) = A(t)² - 4B(t).
```

The explicit coefficients A, B and nine section coordinates are
in [parent-model.json](data/parent-model.json). Set

```
d(t) = -33994575 t² + 284943570 t + 171517921.
```

Define polynomials in a rational parameter s by

```
N = s² - 41108s + 250948995
D = s² + 33994575
V = 20554D + s(N-D).
```

My family is

```
E_s: y² = x(x² + A_s(s)x + B_s(s)),
A_s(s) = D⁴ A(N/D),
B_s(s) = D⁸ B(N/D).
```

The coefficients have degrees eight and sixteen and are represented
exactly by these substitution formulas and the parent coefficients.
The [family-model.json](data/family-model.json) file records this
model. Over Q(s), E_s has Mordell–Weil rank exactly 11 and
rational torsion exactly Z/2Z.

## 1. The common rank-nine K3 parent

All nine parent point equations are verified over Q(t). At t=2,
the ten projections to the order-three subgroups of the good
reductions listed in [parent-certificate.json](data/parent-certificate.json)
give a matrix of rank nine modulo 3. The torsion bound from good
reductions at that specialization is 2. An integer relation
modulo torsion can be divided to have primitive coefficients,
and reduction modulo 3 forces every coefficient to be divisible
by 3, a contradiction. Thus the nine points are independent.

The parent has eight I2 fibers and eight I1 fibers, with good
fiber at infinity. This follows from the degree-eight squarefree
coprime polynomials B and C, since the discriminant is
16B²C. Resolving the eight I2 nodes in the good reduction at 83,
the verifier counts #X(F83)=8320. The Frobenius trace on H² is
8320−83²−1=1430.

If the rational Mordell–Weil rank were at least ten, the
Shioda–Tate formula would give at least twenty rational
Néron–Severi classes (two from the trivial lattice before the
fiber components, eight from the I2 fibers, and ten sections).
Their classes contribute twenty eigenvalues 83. The other two
eigenvalues of H² have absolute value 83 by the Weil bound,
so the trace would be at least 18×83=1494. The actual trace is
smaller, which proves the parent rank is exactly nine.

## 2. A quadratic twist of exact rank two

The twist by d is

```
E^(d): y² = x(x² + Adx + Bd²).
```

Its 2-isogenous curve is

```
E'^(d): y² = x(x² - 2Adx + Cd²).
```

For a squareclass h supported on C, a norm identity

```
(hR-A)² - h n² = 4B
```

with R=λ²d gives a rational point on E'^(d). Set M=λd and
L=dn. The point is

```
X = hM²
Y = hML.
```

I obtained two such identities for the same quadratic character d:

| Factors supporting h | λ |
| --- | --- |
| (115t+31)(219t+55) | 13/14500 |
| (139t+55)(795t+439) | 27/108100 |

In each case h is normalized to be 1 at t=−5/24. The exact
h, R and n polynomials are in
[twist-certificate.json](data/twist-certificate.json).
The verifier checks the two norm identities and both dual point
equations. The h classes, together with the torsion class C,
are independent in Q(t)*/Q(t)*², since every nonempty product
is nonsquare. The primal image contains the nonsquare torsion
class B. The two-isogeny rank formula gives rank at least two.

To obtain the matching upper bound, write each possible Kummer
class as a constant times a squarefree product of the irreducible
factors of Bd (or Cd on the dual side). Outside these factors,
the x-coordinate has even valuation. At an opposite simple
discriminant root the class reduces to a square in the residue
field. One such rational root fixes the constant modulo squares.

At a simple twist root with uniformizer π, write the twisted
coefficients as a=πa₁ and b=π²b₂. The Kummer covering equation is

```
L² = hM⁴ + aM²e² + (b/h)e⁴.
```

Taking M,e primitive locally, if v(h)=0 then one of h or b₂/h
must reduce to a square. If v(h)=1, put h=πu. Both M and e must
be units, and cancellation of the leading term requires

```
u z² + a₁z + b₂/u = 0
```

for a nonzero square z=(M/e)² in the residue field. These
conditions and the opposite-root conditions are necessary
at good reductions, and suffice to upper-bound the possible
images.

The verifier enumerates the support masks with respect to the
eight linear factors of B and d on the primal side, and the
four linear factors of C, its irreducible quartic factor, and
d on the dual side. Applying the residue tests at the thirty
good primes in [support-certificate.json](data/support-certificate.json)
leaves the following masks.

| Image | Surviving masks | Size upper bound |
| --- | --- | ---: |
| Primal | 0, 255 | 2 |
| Dual | 0, 5, 10, 15, 16, 21, 26, 31 | 8 |

The bit order is the order of roots listed in the verifier,
with the quartic and twist factors appended as indicated.
The standard two-isogeny formula gives

```
rank E^(d) = log2(|alpha| × |alpha_dual|) - 2 ≤ 2.
```

The two independent directions attain this bound, so the twist
has exact rank two.

## 3. The rational parameter and eleven sections

The conic v²=d(t) contains the rational point (1,20554).
Taking its line of slope s gives

```
t = N/D
v = V/D
s = (v-20554)/(t-1).
```

The identities v²=d(t) and the inverse slope are verified
exactly, so the conic function field Q(t,√d) is Q(s).
Scaling the pulled-back coordinates by D⁴ and D⁶ gives
the displayed E_s model.

For each of the nine parent points (x_i(t),y_i(t)), the
corresponding point on E_s has coordinates

```
(D⁴ x_i(N/D), D⁶ y_i(N/D)).
```

For each of the two dual-twist points (X,Y) in section 2,
the dual isogeny to E^(d) gives

```
x0 = (X - 2Ad + Cd²/X)/4
y0 = Y(1 - Cd²/X²)/8.
```

The additional two points on E_s are

```
(D⁴ (x0/d)(N/D), D⁷ (y0/d)(N/D)/V).
```

These formulas, together with the exact parent coordinates and
norm witnesses, specify all eleven points as rational functions
of s. The verifier checks their equations on E_s individually.

The degree-two Galois extension Q(t,√d)/Q(t) splits the
Mordell–Weil group tensored with Q into invariant and
anti-invariant subspaces, the latter identified with the twist.
The two twist directions and the nine parent directions
therefore give eleven independent sections. The exact parent
and twist ranks imply

```
rank E_s(Q(s)) = rank E(Q(t)) + rank E^(d)(Q(t)) = 9 + 2 = 11.
```

## 4. Exact torsion and infinitely many rational fibers

The split fiber t=1 corresponds to a rational s under the
given map. The original curve has good reduction at 11 and
23, with respective group orders 18 and 32. Their gcd is 2.
The visible section (0,0), together with the injectivity
of torsion specialization at a smooth rational fiber,
gives exact generic C2 torsion. The same finite-reduction
bound also verifies C2 on the twist and its dual at the
split fiber, as used in the independence argument.

The j-invariant is nonconstant. The rational parameter line
has infinitely many rational points reducing to the chosen
smooth split fiber at the two good primes. At such points
the same reduction bounds establish exact C2. Silverman's
specialization theorem preserves the eleven independent
directions outside a finite exceptional set. The nonconstant
j-invariant then gives infinitely many distinct rational
isomorphism classes of rank at least eleven.

## Reproducibility

Run `python verify.py` from this directory. The exact data
are in [data/](data/), and the verifier independently
recomputes the finite-field rank certificates, twist norm
identities, two-isogeny image bounds, the rational map, and
all eleven point equations.
