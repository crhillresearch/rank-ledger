# Proof notes for seven infinite C2-torsion families of rank at least 12

C. R. Hill — December 19, 2026

## The statement

Let E be the Elkies–Klagsbrun K3 member with moduli parameter 11/5,
given over Q(t) by

```
E: y² = x(x² + A(t)x + B(t)),
C(t) = A(t)² - 4B(t).
```

The exact coefficients and nine parent points are in
[source-family.json](proof/source-family.json).
Set

```
d(t) = -33994575 t² + 284943570 t + 171517921.
```

For each quadratic q in the following table let C_q be the smooth
projective model of v²=d(t), w²=q(t).

| Family | a | b | c |
| --- | ---: | ---: | ---: |
| 1 | 749549625 | 945894290 | 293894489 |
| 2 | 12000265 | 7133690 | 1098049 |
| 3 | 33948441 | 147853446 | 72792049 |
| 4 | 7881561 | 2451570 | 1680025 |
| 5 | 211401 | 1637646 | 1192489 |
| 6 | 3025/4 | 5720 | 12059/4 |
| 7 | 808246 | 862840 | 308779 |

Here q(t)=a t²+b t+c. All seven C_q are genus-one curves of positive
rational rank. On each, E has exact rank 12 and exact rational torsion C2.
The nonconstant j-invariant and specialization theorem give infinitely
many rational isomorphism classes of rank at least 12 and exact C2.

## 1. The common rank-nine parent

The nine point equations and finite-reduction independence certificate
are replayed in [verify_norm_collision.py](proof/verify_norm_collision.py).
At t=2 the ten reduction projections modulo 3 span dimension nine.
The certificate includes the prime 227. Exact C2 torsion at the smooth
specialization implies generic C2, so these points are independent modulo
torsion.

The parent has eight I2 fibers, eight I1 fibers, and good fiber at
infinity. A point count at the good prime 83 gives #X(F83)=8320,
hence Frobenius trace 1430 on H². If the rational rank were at least
10, Shioda–Tate would give at least 20 rational Néron–Severi classes.
The Weil bound on the remaining two eigenvalues would force the trace
to be at least 18×83=1494. Thus the parent rank is exactly nine.
[verify_parent_and_twist_rank.py](proof/verify_parent_and_twist_rank.py) replays
the fiber and point-count checks.

## 2. Two independent directions on the d twist

Write E^(D) for y²=x(x²+ADx+BD²). Its 2-isogenous curve is
y²=x(x²−2ADx+CD²). For a squareclass h supported on C, the norm identity

```
(hR-A)² - h n² = 4B
```

produces a point on the dual twist when R=λ²D. Set M=λD, N=Dn.
The dual point is (X,Y)=(hM²,hMN). Its image on E^(D) is

```
X0 = (X - 2AD + CD²/X)/4
Y0 = Y(1 - CD²/X²)/8.
```

Over the quadratic extension adjoining √D the point on E is
(X0/D, Y0/(D√D)).

Two norm identities arise for the same character d, with h
supported on (115t+31)(219t+55) and (139t+55)(795t+439), normalized
at t=−5/24. The λ values are 13/14500 and 27/108100. The exact n
polynomials and equations are in
[norm_collision_certificate.json](proof/norm_collision_certificate.json).
The two h classes together with C are independent modulo squares.
The primal Kummer image contains B. The two-isogeny rank formula
therefore gives rank at least 2 for E^(d).

The support descent bounds the primal and dual images by
sizes 2 and 8, respectively. Thus rank E^(d)=2. The d-conic is rational:

```
D_s = s² + 33994575
N_s = s² - 41108s + 250948995
t = N_s/D_s
v = (20554 D_s + s(N_s-D_s))/D_s.
```

Its pullback has exact rank 11 over Q(s), by the invariant and
anti-invariant decomposition.

## 3. Five bases with a common split fiber

The exact rank-one witnesses for the first five q are in
[split_bases.json](proof/split_bases.json).
The first comes from the dual norm identity above. The other four come
from primal norm identities, using the corresponding coefficients A,B
in the Kummer equation. Each witness has R/q square and h independent
of the torsion class on its isogeny side, which proves a nonzero
rank direction on E^(q).

The two-isogeny support calculation bounds the primal and dual
Kummer images using opposite simple roots to fix the constant squareclass,
and necessary residue and valuation conditions at twist roots modulo
good primes. At an opposite simple discriminant root, the class must be a square
in the residue field. This fixes the constant modulo squares at a
rational anchor. At a simple twist root, write the local twisted
coefficients as a=πa₁ and b=π²b₂, with π a uniformizer. In the covering
quartic

```
N² = hM⁴ + aM²e² + (b/h)e⁴,
```

take M,e primitive locally. If v(h)=0, either h or b₂/h must be a
square modulo π. If v(h)=1, writing h=πu, both M,e must be units
and the leading terms must cancel. Thus u z²+a₁z+b₂/u=0 for some
nonzero square z=(M/e)² in the residue field. These necessary
conditions remain valid at good reductions and give finite upper
bounds for the Kummer images.
The rank formula is

```
rank = log2(|alpha| × |alpha_dual|) - 2.
```

For every one of these five q the resulting upper bounds for d, q,
and dq are 2, 1, and 0, respectively.
[split_twist_descent.py](proof/split_twist_descent.py)
recomputes the finite residue constraints, with the results in
[split_twist_descent.json](proof/split_twist_descent.json).
The lower section certificates make all three bounds exact.

At t=1, v=20554 and the respective w values are
44602, 4498, 15956, 3466, and 1744. The four simple branch points give
genus one by Riemann–Hurwitz. The quotient by the simultaneous sign
involution is the quartic Y²=d(t)q(t). Its rational Jacobian point,
explicit quartic map, and good-prime orders are checked by
[split_bases.py](proof/split_bases.py).
The orders have gcd 2 and the recorded point has nonzero y, so it
has infinite order. The quotient isogeny gives positive rational
rank on C_q.

## 4. Two further bases from the rank-11 conic

The last two q were recovered from quartics F(s)=q(N_s/D_s)D_s²
on the rational rank-11 conic. Both are squarefree and each has a
rational point above s=8625, with wD_s equal to 4236447600 and
39811297680, respectively. Their quartic-to-Jacobian identities,
nontorsion points, and smooth split fibers are recorded in
[conic_bases.json](proof/conic_bases.json).

The dual-twist section coordinates are in
[conic_twist_sections.json](proof/conic_twist_sections.json).
Each has nontrivial Kummer mask 6, giving rank at least one on E^(q).
The original-character support descent leaves rank upper 2 on q and
upper 1 on dq. A complete second descent eliminates the remaining possible directions
(mask 9 on q and mask 15 on dq) by complete second descent.

For the missing q class, write Z=hM²−Aq, so Z²−hn²=4Bq².
The rational norm conic w²=h has two rational branch points.
The parity of every divisor valuation of a norm solution is represented
by a polynomial allocation of factors of the fixed norm. The two
branch values fix its sign. The ratio to a reference is a square
of a norm-one rational function, which Hilbert 90 expresses as
(U+wV)/(U−wV). Consequently any section would require

```
Y² = R(U²−hV²)² + 8Z0 U²V² + 4n0 UV(U²+hV²),
R = (Z0+Aq)/h.
```

There are 384 reference seeds across the two q's, covering all
parity classes including conjugates. The exact local Hilbert-symbol
obstructions at simple B roots exclude every reference. At the
exceptional node, the square equation has odd valuation, so the
specialization obstruction cannot be bypassed there.

For the product character, the norm curve w²=h has genus one with
four rational branch points. Nine parity bits and the two independent
Picard 2-torsion classes account for all 2048 squareclasses k. The
branch norm condition leaves 256 classes for each q. Any solution
would require simultaneous squares

```
W² = k(U²−hV²)
Y² = k(RU²+2n0 UV+(Z0−Adq)V²).
```

For every remaining class, a specified rational specialization and
prime-power computation excludes both primitive projective charts.
The complete parity and divisor arguments are in the
[second-descent note](proof/SECOND_DESCENT.md), and the independent rational verifier
[verify_second_descent.py](proof/verify_second_descent.py) replays
384 node obstructions, 2048 branch tests, and 512 simultaneous-square
obstructions. Hence these two q twists also have exact rank 1 and
their dq twists exact rank 0.

## 5. Rank, exact torsion, and infinitely many specializations

Each extension L=Q(t,√d,√q) is biquadratic, since the quadratics are
coprime and squarefree. Tensoring E(L) with Q splits it into the four
character spaces of the Galois group. Their ranks are the ranks over
Q(t) of E, E^(d), E^(q), E^(dq), respectively. For all seven fields,

```
rank E(L) = 9 + 2 + 1 + 0 = 12.
```

For families 1–5 the split fiber t=1 has good reduction orders 18 and
32 at 11 and 23. Their gcd is 2. Families 6–7 have explicit smooth
split fibers with good-reduction orders of gcd 2, checked in the
positive-base replay. Injectivity of torsion specialization, together
with the visible (0,0), gives exact C2 over each function field.

With a split smooth fiber as the rational origin of the parameter
curve, a finite-index subgroup of multiples of a nontorsion point
lies in the prescribed good-reduction neighborhoods of that fiber.
All corresponding elliptic curves have exact C2. Silverman's
specialization theorem preserves the twelve independent directions
outside a finite exceptional set. The nonconstant j-invariant and
finite-degree parameter map give infinitely many distinct rational
isomorphism classes for each construction.

## Reproducibility

Run `python verify.py` to replay the seven constructions. The
[proof directory](proof/) contains the exact parent model, section
coordinates, norm identities, parameter-base certificates, descent
receipts, and verification scripts. The verifier regenerates
intermediate calculations in a temporary directory.
