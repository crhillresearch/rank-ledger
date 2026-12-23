# Construction and rank certificates

**C. R. Hill · December 22, 2026**

Let $K=\mathbb Q(T)$. For each of the five signed pairs of integers in the [family table](README.md), the following prescription defines an elliptic curve $E/K$ and 22 points in $E(K)$.

## 1. Auxiliary curve and sextuple

Set

$$
v=\frac{T^2-1}{2T},\qquad p=v-1,\qquad q=\frac p{p+1},\qquad \lambda=2pq.
$$

On the auxiliary elliptic curve

$$
J:\quad y^2=x(x-1)(x-\lambda),
\qquad M=\left(q^2,\frac{q^2(2p+1)}{p+1}\right),
$$

compute the signed multiples $nM$ and $mM$ using the elliptic curve group law. For an auxiliary point $U$, put

$$
i(U)=q+\frac{y(U)+y(M)}{x(U)-x(M)},\qquad
h(U)=\frac{2(p-i(U))}{i(U)^2-1}.
$$

Write $h=h(nM)$, $k=h(mM)$ and define

$$
s=\frac{1+hk}{k-h},\qquad R=\frac{h+k}{k-h},\qquad t=\frac{hk-1}{k-h}.
$$

The six entries of the Diophantine sextuple $D=(d_0,\ldots,d_5)$ are

$$
\begin{aligned}
d_0&=s+t,&d_1&=s-t,\\
d_{2,3}&=s+Rp\pm\sqrt{(s+Rp)^2+1-p^2},\\
d_{4,5}&=s+Rq\pm\sqrt{(s+Rq)^2+1-q^2}.
\end{aligned}
$$

The radicands are squares in $K$. One may choose either sign within each pair. The replay uses reduced rational-function square roots consistently. All six entries are nonzero and distinct, and $1+d_i d_j$ is a square in $K$ for each $i<j$. These identities are checked by exact polynomial arithmetic.

## 2. The target elliptic curves and their points

Let $e_r$ be the $r$th elementary symmetric polynomial of the six entries. Define

$$
\begin{aligned}
S&=e_1/2,& z&=(e_2-S^2)/2,& J_0&=e_3-2Sz,\\
V&=e_4-z^2,& W&=e_5+J_0,& \kappa&=S^2-4(1+z).
\end{aligned}
$$

The target curve is $E:y^2=C(x)$, with the monic cubic

$$
C(x)=[S(x+V)-2(1+z)J_0-2W]^2
+(x-\kappa)[(x+V)^2+4e_6x-4J_0W].
$$

This expression, together with the auxiliary multiples, specifies the coefficients exactly for all five families. Write $C(x)=x^3+ax^2+bx+c$. The reduced rational function

$$
j(T)=1728\frac{4A^3}{4A^3+27B^2},\qquad
A=b-a^2/3,\quad B=c-ab/3+2a^3/27
$$

is defined and nonconstant, so the generic curve is nonsingular.

The 22 abscissae come from Prokhorenkov's direct formulas. They consist of one at $\kappa$, fifteen indexed by the unordered pairs of sextuple entries, four from regular subsets obtained by omitting indices $(2,3)$, $(4,5)$, $(0)$, $(1)$, and two conjugate abscissae. The pair abscissae are

$$
x_{ij}=\frac{[(d_i+d_j)^2-S(d_i+d_j)-d_i d_j+z]^2}{1+d_i d_j}.
$$

For the four regular-subset points, let $I$ be the omitted index set. Define $(P,r,w)$ as follows. For a singleton $I=\{i\}$, put

$$
P=d_i,\qquad r=1,\qquad w=d_i+e_6/d_i.
$$

For a pair $I=\{i,j\}$, put

$$
P=d_i+d_j,\qquad r=\sqrt{1+d_i d_j},\qquad
w=P+\frac{[P+r(d_i-d_j)][P^2-2SP+4(1+z)]}{P^2-4r^2}.
$$

With $m_0=2r-P$ and $L=2(Sr-1-z-r^2)$, the corresponding abscissa is

$$
x_I=\frac{r^2J_0+W-wL/2+m_0(w^2/4-e_6)}r-V.
$$

For each retained subset of size four or five, its elementary symmetric polynomials $f_i$ satisfy

$$
f_4=\frac{(f_1-f_5)^2}{4}-f_2-1,
$$

where $f_5=0$ for a subset of size four.

For the last two points, use $d=pq$, $l=p+q$, and $G=s^2-(d+1)^2R^2$. Define

$$
\begin{aligned}
U={}&(d^4+2d^3-12d^2-18d+11)/2\\
&+(d^3+2d^2-4d-7)s^2-(d^4+2d^3-4d^2-6d+5)R^2\\
&-(d^3+2d^2+3d+4)lsR\\
&-G[(2d+1)s^2+2dlsR+(d^2-1)R^2]/2,\\
Z={}&ls(G-d^2-2d+1)+dR[(d+3)G+d^3+5d^2+5d-1].
\end{aligned}
$$

Their abscissae are $x_\pm=(U\pm tZ)/(d+2)-V$. The universal identities for these two points use

$$
1+(p+1)^2=\left(\frac{T^2+1}{2T}\right)^2.
$$

For every abscissa above, take $y=\sqrt{C(x)}$ in $K$. The compact verification checks the hypotheses of the universal identities and the 15 pair square identities, then checks every specialized point equation. The expanded verification computes all 22 generic ordinates and checks their squares against $C(x)$ in $K$.

## 3. Independence and exact trivial torsion

At each of $T=2,3$ the 22 points specialize to rational points on a nonsingular curve. For a good-reduction prime $p_0$ write $N=\#E(\mathbb F_{p_0})$. For a prime $\ell$ dividing $N$ exactly once, reduction followed by multiplication by $N/\ell$ gives a homomorphism to the order-$\ell$ subgroup. Taking discrete logarithms relative to a nonzero element of that subgroup yields a row in $\mathbb F_\ell^{22}$.

For each of the five families the rows at $T=2$ span $\mathbb F_5^{22}$ and the rows at $T=3$ span $\mathbb F_7^{22}$. The certificates contain each prime, its exact point count and its row of discrete logarithms. All the point sums and counts are computed in finite fields, with exact arithmetic.

The good-reduction orders have gcd one in each certificate. For a torsion prime equal to a reduction characteristic, the orders at the remaining good primes exclude that primary torsion as well. Thus the specialized curves have trivial rational torsion.

If the specialized points were dependent, a nonzero integral relation could be made primitive by dividing by the gcd of its coefficients, since the specialized group is torsion-free. Reduction of that primitive relation modulo $\ell$ contradicts the full-rank matrix. Hence the 22 specialized points are independent. Specialization is a group homomorphism, so any generic relation also specializes to a relation. Torsion injects under good specialization in characteristic zero. We obtain

$$
\operatorname{rank} E(\mathbb Q(T))\ge 22,\qquad
E(\mathbb Q(T))_{\mathrm{tors}}=0.
$$

## 4. Comparison of the families

The degree of a reduced rational $j$-map is the maximum of its numerator and denominator degrees. These are 2048, 2496, 3072, 3456 and 4224 respectively for the five families. The exact reduced coefficient arrays are regenerated from the equations and checked against archived SHA-256 digests.

Degrees multiply under composition of nonconstant rational maps. Since the five degrees are distinct and no one divides another, the five families are pairwise inequivalent under rational Möbius reparameterization or direct rational base change. None of these five degrees is divisible by 1344 or 336, the degrees of the specified published Prokhorenkov map and its rational quotient. Thus neither published map yields any of these five by direct rational base change.

The comparison concerns those explicit maps. Common algebraic base changes and comparisons with other constructions, including Naskręcki's family, remain open. The universal sextuple and section identities belong to the published Prokhorenkov construction. The contribution here is the choice of auxiliary multiples, the five resulting degree-distinct maps and their exact rank and torsion certificates. The exact generic ranks and publication priority remain open.
