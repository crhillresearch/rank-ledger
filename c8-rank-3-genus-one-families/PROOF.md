# Construction and proof

**C. R. Hill · December 22, 2026**

## 1. Universal curve

Use the elliptic curve

$$
E_v:\quad y^2=x(x^2+A(v)x+B(v)),
$$

where

$$
A(v)=1-8v+16v^2-16v^3+8v^4,\qquad B(v)=16v^4(v-1)^4.
$$

Its marked point

$$
T=(-4v^3(v-1),4v^3(v-1)(2v-1))
$$

has order eight. In fact $x(2T)=4v^2(v-1)^2$ and $4T=(0,0)$. The curve is nonsingular away from finitely many parameters and has a nonconstant $j$-invariant.

The discriminant is $16B^2(A^2-4B)$, where

$$
A^2-4B=(2v-1)^4(8v^2-8v+1).
$$

The minimal elliptic surface is a K3 surface with multiplicative fibers $I_8,I_8,I_4,I_2,I_1,I_1$ at $0,1,1/2,\infty$ and the two roots of $8v^2-8v+1$, respectively. The fiber-root rank is 18. The geometric Picard rank bound 20 and Shioda–Tate therefore give rank zero for the universal curve over $\mathbb Q(v)$.

## 2. Families A and B

Let $C_A,C_B$ denote the smooth projective models of the following systems. For each, the target elliptic curve is $E_v$ over the function field of the joint parameter curve.

**Family A**

$$
\begin{aligned}
z_1^2&=-3v^2-4v+4,\\
z_2^2&=v^2-v+9/100,\\
z_3^2&=15v^2-47v/2+9.
\end{aligned}
$$

A rational anchor is $(-10/21,16/7,187/210,34/7)$. The three character square roots yield sections with abscissae

$$
\begin{aligned}
X_1&=-4v^3(3v-2),\\
X_2&=-4v(v-1)^3(10v-1)/(10v-9),\\
X_3&=v^2(4v-3)^2(10v-9)/(8(3v-2)).
\end{aligned}
$$

**Family B**

$$
\begin{aligned}
z_1^2&=-v^2+65v/72-25/144,\\
z_2^2&=15v^2-13v/2+1/2,\\
z_3^2&=5v^2-17v/9+5/36.
\end{aligned}
$$

A rational anchor is $(409/1202,481/3606,95/601,494/1803)$. The three section abscissae are

$$
\begin{aligned}
X_1&=-(v-1)^4(8v-5)(18v-5)/(4(3v-2)^2),\\
X_2&=(v-1)^2(4v-1)^2(10v-1)/(8(3v-1)),\\
X_3&=4(4v-1)^2(10v-1)(18v^2-10v+1)^2/
((6v-1)^2(18v-5)).
\end{aligned}
$$

The full ordinates are $Y_i(v)z_i$, with all six rational functions $Y_i$ given in [families-ab.json](data/families-ab.json). Their equations $X_i(X_i^2+AX_i+B)=z_i^2Y_i^2$ are checked exactly. The section formulas are taken from Dujella–Kazalicki–Peral, §3, entries 3, 13, 16 for A and 9, 16, 18 for B, with the last formula in each case reflected by $v\mapsto1-v$.

The three branch pairs of each base form a spanning tree on four vertices. Their parity vectors are independent over $\mathbb F_2$, so each joint field gives a geometrically connected degree-eight cover of the $v$-line. At any of the four branch values the inertia group has order two. Riemann–Hurwitz gives

$$
2g-2=8(-2)+4\cdot4=0.
$$

Thus each smooth projective parameter curve has genus one and a rational point.

### Positive rank of the bases

In the degree-eight fields the respective four-place quadratic characters are

$$
\begin{aligned}
D_A&=-3(v-9/10)(v-2/3)(v-1/10)(v+2),\\
D_B&=-15(v-5/8)(v-1/3)(v-5/18)(v-1/10).
\end{aligned}
$$

For $Z^2=D_i(v)$ choose the least rational root $r_0$ of $D_i$, set $t=1/(v-r_0)$ and $W=Zt^2$. If $L$ is the leading coefficient of the resulting cubic, put $X=Lt$ and $Y=LW$. The cubic equations and rational points obtained from the anchors are

$$
\begin{aligned}
J_A:\quad Y^2&=X^3-\frac{5827}{100}X^2+\frac{28014}{25}X-\frac{4450572}{625},\\
P_A&=(12789/400,341649/8000),\\
J_B:\quad Y^2&=X^3-\frac{2779}{720}X^2+\frac{16513}{3600}X-\frac{2401}{1500},\\
P_B&=(29449/21660,117845/987696).
\end{aligned}
$$

For $J_A$ the orders at 11 and 13 are 12 and 16, and $[4]P_A\bmod19=(0,14)$. For $J_B$ the orders are 16 and 12 at 11 and 13, and $[4]P_B\bmod11=(6,0)$. Hence both points have infinite order. Each degree-four map from the full genus-one base to its quadratic subcover becomes an isogeny after choosing rational origins. Its deck kernel is the full rational two-torsion subgroup, so its source Jacobian has the same $j$-invariant as the displayed quotient. In particular both full parameter curves have positive rational rank.

## 3. Family C

Use the smooth quartic model

$$
C_C:\quad z^2=D(u)=u^4+9u^3-2131u^2-7560u+1075060,
$$

and the rational parameter

$$
v=\frac{N(u)}{M(u)},\quad
\begin{aligned}
N&=12u^3-644u^2-23520u+1037232,\\
M&=u^4-1456u^2-14112u+1059184.
\end{aligned}
$$

For an integral-polynomial coefficient model, set

$$
A_C=M^4 A(N/M),\qquad B_C=M^8 B(N/M),\qquad
E_C:\ y^2=x(x^2+A_Cx+B_C).
$$

The three sections and order-eight point are given by the exact rational functions in [family-c.json](data/family-c.json). Two ordinates are rational in $u$, and the third has the form $zY_3(u)$. All three section identities are checked over the function field. The third section's abscissa is

$$
\frac{4096(u-63)^3(u-28)^2(u-14)^3(u+2)^3(u+28)^2(u+42)^2(3u-98)^2}{(u^2+4u-1036)^2}.
$$

The cover is obtained from the first MacLeod rank-two family via

$$
w=-\frac{(u-28)(u+28)}{2(u-63)},\qquad
v=\frac{28-6w}{w^2+28}.
$$

Let $D_1=w^2+126w+784$ and $D_2=w^2-9w/2+1$. The deck involution $w\mapsto 14(w+6)/(3w-14)$ preserves $v$ and exchanges the two squareclasses. The first squareclass becomes a square over $\mathbb Q(u)$, while the second pulls back to $D(u)$ modulo squares. This transports the second inherited section to a new independent character of the joint field.

The quartic has nonzero discriminant $747423186924960000$. Put $q=1/u$, $Z=z/u^2$. The Jacobian map is

$$
X=\frac{2(Z+1)+9q}{q^2},\qquad Y=\frac{(X^2-4300240)q-9X+15120}{2}.
$$

It yields the elliptic curve

$$
J_C:\quad Y^2=X^3-2131X^2-4368280X+9308044900.
$$

The point at $(q,Z)=(0,-1)$ extends to $(8605/4,-16965/8)$ on $J_C$. Its torsion bound is 8 by good reduction and its eighth multiple modulo 19 is $(16,7)$, so $J_C$ has positive rational rank. Rational anchors on the original quartic include $(-41,91)$, $(182,32872)$ and $(-203/3,28469/9)$.

## 4. Rank lower bounds and exact torsion

At all five anchor fibers, the included verifier reconstructs the three points, verifies the marked point's exact order eight and computes good-reduction group orders with gcd eight. Torsion of primary order equal to a reduction characteristic is excluded using the other good primes. Exact cyclic order-eight torsion follows on the samples and, by injectivity of torsion under smooth specialization, over all three function fields.

At a good prime $p$ with $3\mid N_p=\#E(\mathbb F_p)$ and $9\nmid N_p$, multiply the reduced points by $N_p/3$ and take discrete logarithms in the resulting order-three subgroup. This produces rows over $\mathbb F_3$. At every anchor a three-row matrix has nonzero determinant modulo 3. The ordered determinants of the independent replay are

| Family | Anchor parameter | Determinant |
| --- | --- | ---: |
| A | $v=-10/21$ | $-1$ |
| B | $v=409/1202$ | $2$ |
| C | $u=-41$ | $-1$ |
| C | $u=182$ | $-1$ |
| C | $u=-203/3$ | $-5$ |

Any relation among the specialized points modulo torsion would yield a primitive integral relation after dividing the coefficients by their gcd. The projections annihilate torsion because its order is eight, and the full-rank matrices rule out the reduced primitive relation. Thus the three sections are independent on each parameter function field by specialization.

## 5. Exact rank upper bounds

For A and B, the rational Mordell–Weil space over the degree-eight multiquadratic extension decomposes into the base space and the seven nontrivial quadratic-character spaces. The base rank is zero by §1. The three generator characters each have rank upper bound one, and the other four have rank zero, as certified by two-isogeny descent. The files [character-descent.json](data/character-descent.json) and [upper_bounds.py](replay/upper_bounds.py) contain and replay the relevant finite obstructions. The sum of the bounds is three for each family.

For C, over $\mathbb Q(w)$ the ranks of the untwisted curve and its $D_1$ and $D_2$ twists are each one. Indeed, the published first MacLeod rational family has exact rank two (Dujella–Kazalicki–Peral, Theorem 1), the two known independent directions give rank one in each of the untwisted and $D_1$ spaces, and deck conjugacy gives the $D_2$ space the same rank.

The remaining product character $D_1D_2$ is equivalent modulo squares to $81v^2-81v+4$. The quadratic discriminant of the $w$-map is $4(9+28v-28v^2)$. Set $t=2v-1$ and $s=t^2$. After scaling $x,y$ by $4,8$, the rational model becomes

$$
E_s:\quad y^2=x(x^2+2(s^2+2s-1)x+(s-1)^4).
$$

The product-character rank over $\mathbb Q(w)$ is the sum of the four ranks over $\mathbb Q(s)$ twisted by

$$
81s-65,\quad s(81s-65),\quad (81s-65)(16-7s),\quad s(81s-65)(16-7s).
$$

Each of these twists has exact rank zero by the two-isogeny descent certificates in [product-descent.json](data/product-descent.json).

For completeness, the descent uses the following finite enumeration. For a model $y^2=x(x^2+ax+b)$ the dual has coefficients $-2a,a^2-4b$. A Kummer class is represented by $h=c\prod f_i^{m_i}$, with $m_i\in\{0,1\}$, $f_i$ the distinct monic irreducible factors of $b$, and $c$ a rational squareclass. At a smooth simple root $r$ of the twisting polynomial, the valuations of the primitive covering equation

$$
N^2=hU^4+aU^2V^2+(b/h)V^4
$$

constrain the leading unit of $h$. Writing $a_1$ and $b_2$ for the leading coefficients of $a$ and $b$ at $r$ after removing their orders one and two, respectively, the even mask allows unit squareclasses $1,b_2$. The odd mask allows the roots of $X^2+a_1X+b_2$, when rational. Removing the unit of the prescribed polynomial support fixes the finite list of constants $c$. Intersecting the lists at all smooth branch roots, then testing both primitive projective charts modulo prime powers and the real-place condition at regular specializations, excludes the saved classes. These are necessary conditions, sufficient for the asserted upper bounds. If the two Kummer images have sizes $n_1,n_2$, the two-isogeny formula gives $2^{r+2}=n_1n_2$.

The verifier regenerates the candidate sets, checks every applicable saved exclusion and checks the remaining counts. Together with §4 and the published parent rank used for C, this proves exact rank three for all three function fields.

## 6. Infinitely many rational specializations

Each genus-one parameter curve has positive rational rank. Fix a rational anchor and choose it as origin. There is an open neighborhood at each of the finitely many good primes used for the exact torsion certificate in which the same good reduction persists. The intersection of these conditions contains an infinite finite-index subgroup of rational multiples of a nontorsion base point, by continuity and compactness of the local elliptic groups.

The parameter heights are unbounded along that subgroup. The elliptic specialization theorem preserves independence of the three sections for points of sufficiently large height. All remaining fibers in the subgroup have exact order-eight torsion. The parameter maps and $j$-maps are nonconstant of finite degree, so infinitely many distinct rational isomorphism classes occur.

## 7. Comparison and attribution

The four geometric branch values of each new degree-eight cover are specified by the following primitive polynomials.

| Family | Branch polynomial in $v$ |
| --- | --- |
| A | $300v^4+100v^3-773v^2+436v-36$ |
| B | $4320v^4-5772v^3+2584v^2-455v+25$ |
| C | $(81v^2-81v+4)(28v^2-28v-9)$ |

The three published 2012/2021 controls have branch sets $\{-1/8,1/10,1/3,3\}$, $\{-2,-1/8,1/3,3\}$ and $\{-2,1/10,1/3,3\}$. Their base $j$-invariants are $448768940946481/252430880625$, $3550014724/1334025$ and $1499221444/189225$. The corresponding six old and new base $j$-invariants are pairwise distinct.

For an exact-C8 fiber the ratio $x(T)/x(2T)=v/(1-v)$ is invariant under a rational isomorphism fixing the unique rational point of order two. Up to sign an order-eight generator is $T$ or $3T$ and the latter inverts the ratio. Thus the same rational isomorphism class can arise from parameters $v$ and $1-v$ only.

After allowing either reflection, every pair of the six covers has union of branch supports of size at least five. The covers are geometrically Galois. Each component of a fiber product therefore ramifies at the union of the branch sets, with inertia at least two. Riemann–Hurwitz gives genus greater than one. By Faltings' theorem the two corresponding sets of rational isomorphism classes have finite intersection. This proves distinction among A, B and C and from the three tested earlier constructions.

The source point formulas and rank-two parent are credited to their published authors. The particular joint fields, rational anchors and certificates are the contributions here. The three results tie the existing infinite-family bound. Comparison with the 2026 equations of Dujella–Peral–Youmbai and Naskręcki, and publication priority, remain pending.
