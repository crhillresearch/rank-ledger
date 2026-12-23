# Construction and rank proof

**C. R. Hill · December 22, 2026**

## 1. Universal elliptic curve

Use the known order-ten family

$$
E_u:\quad y^2=x(x^2+A(u)x+B(u)),
$$

where

$$
\begin{aligned}
A(u)&=-2(u^2+1)(u^4-2u^3-6u^2+2u+1),\\
B(u)&=(u^2-1)^5(u^2-4u-1).
\end{aligned}
$$

The points $(0,0)$ and $U=((u-1)^4(u+1)^2,4u(u-1)^4(u+1)^2)$ have orders two and five respectively. Their sum has exact order ten. The verification checks these orders over the rational function field. At smooth rational specializations Mazur's theorem forces exact cyclic order-ten torsion. Injectivity of torsion under good specialization also bounds the function-field torsion by ten.

The discriminant is $16B^2(A^2-4B)$ with

$$
A^2-4B=256u^5(u^2+u-1).
$$

It is nonzero, and the $j$-map $256(A^2-3B)^3/[B^2(A^2-4B)]$ is nonconstant. The exact rank of this universal curve over $\mathbb Q(u)$ is zero, as proved by injective specialization at $u=7$.

An equivalent coordinate $t$ satisfies $u=1-1/t$. Define

$$
V=2t-1,\quad
a(t)=2(2t^2-2t+1)(4t^4-12t^3+6t^2+2t-1),\quad
b(t)=V^5(4t^2-2t-1).
$$

Then $A(1-1/t)=a(t)/t^6$, $B(1-1/t)=b(t)/t^{12}$, and the target curve in $t$ coordinates is $E_t:y^2=x(x^2+a(t)x+b(t))$. Here $a^2-4b=256t^5(t-1)^5(t^2-3t+1)$.

## 2. October constructions

For families A, B and C let $S=u^2-1$. Each base is the smooth projective model of $w^2=F(u)$. The section is $(x(u),h(u)w)$ on $E_u$.

| Family | $F(u)$ | $x(u)$ | $h(u)$ |
| --- | --- | --- | --- |
| A | $u^4+2u^3+4u^2-2u-1$ | $S^3$ | $2S^3$ |
| B | $-u^4+2u^3+4u^2+6u+9$ | $-(u-1)^5(u+1)$ | $2u(u-1)^5(u+1)$ |
| C | $-u^4+6u^3-8u^2-6u+25$ | $-(u-1)(u+1)^3$ | $u^2(u-1)(u+1)^3$ |

The three squarefree quartics have rational points and genus one. Exact substitution gives $x(x^2+Ax+B)=Fh^2$.

The respective elliptic parameter models and infinite-order points are

$$
\begin{array}{ll}
J_A:Y^2=X^3+4X^2+16,& (0,4),\\
J_B:Y^2=X^3+3456X+61776,& (228,-3564),\\
J_C:Y^2=X^3+X^2+3X+4,& (-1,1).
\end{array}
$$

For A the map from $J_A$ to its quartic is

$$
u=\frac{2-X-Y}{2(X+3)},\qquad
w=\frac{X-2u(u+1)}2.
$$

For B write $r=(X-12)/54$. The map is

$$
u=\frac{Y/162+r+1}{r^2+1},\qquad w=u^2r-3-u.
$$

For C the parameter model is 1324.a1, and the map is

$$
u=\frac{20Y-6X+69}{4(X+1)^2+25},\qquad
w=\frac{(4X+4)u^2+6u-50}{10}.
$$

These maps satisfy the quartic equations exactly and are nonconstant. The infinite-order points on the parameter models certify infinitely many rational points on their quartics. The rational anchors used to certify nontorsion of the displayed sections are

$$
(-5,22),\quad(4/5,103/25),\quad(7/5,92/25)
$$

respectively.

## 3. December construction

Family D uses the $t$ model of §1 and the quartic

$$
w^2=-(3t-2)(4t^3-12t^2+5t+2).
$$

It has the section

$$
x=-\frac{V^4(4t^3-12t^2+5t+2)}{3t-2},\qquad
y=\frac{4t^2(t-1)V^4(2t^2-7t+4)}{(3t-2)^2}w.
$$

One way to obtain the equation is to put $K=2t^3-6t^2+4t-1$ and write $x=V^2p$, where $p=1+t^2(t-1)r$. The point equation reduces to a square condition for $p(16+8Kr+V^2r^2)$. Forcing the second factor to be $(4+mr)^2$ yields $r=8(K-m)/(m^2-V^2)$. Choosing $m=t-1$ gives the displayed quartic and section.

Inverting at the rational branch $t=2/3$ gives the elliptic parameter model

$$
J_D:Y^2=X^3+17X^2-128X/3-4096/27,
$$

with the infinite-order point $(16/3,-16)$. The rational anchor $(t,w)=(4/7,34/49)$ gives the section $(289/117649,52224/40353607)$, which has infinite order.

## 4. Four additional distinct December constructions

Each uses $E_t$ and the smooth projective quartic $w^2=d(t)$. The section is $(x(t),h(t)w)$.

| Family | $d(t)$ |
| --- | --- |
| E | $(8t^2+1)(8t^2-8t+1)$ |
| F | $t(4t^3-4t^2+1)$ |
| G | $(3t+1)(1728t^3-2268t^2+540t+121)$ |
| H | $-(t-1)(4t^3-8t^2+2t+1)$ |

| Family | $x(t)$ | $h(t)$ |
| --- | --- | --- |
| E | $8t^2-8t+1$ | $4t(t-1)^2$ |
| F | $V^2(4t^3-4t^2+1)$ | $8t^2(t-1)^2V^2$ |
| G | $V^2(3t-2)^2(3t+1)/4$ | $t^2(t-1)V^2(3t-2)/8$ |
| H | $-V^3(4t^3-8t^2+2t+1)$ | $8t^2(t-1)^2V^3$ |

Their positive-rank parameter models are

$$
\begin{array}{ll}
J_E:Y^2=X^3+16X^2+256X+4096,& (0,64),\\
J_F:Y^2=X^3-4X+4,& (0,2),\\
J_G:Y^2=X^3+7884X^2+13486500X+6561000000,& (0,-81000),\\
J_H:Y^2=X^3+2X^2-4X-4,& (-1,1).
\end{array}
$$

For F, G and H use inversion at the rational roots $0,-1/3,1$, respectively, bringing the quartic to cubic form. For D this construction uses $2/3$. In general, if $w^2=d(t)$ and $r_0$ is a rational root, put $z=1/(t-r_0)$ and $W=wz^2$. The resulting cubic $W^2=Lz^3+b_2z^2+b_1z+b_0$ gives $X=Lz,Y=LW$ and the monic model $Y^2=X^3+b_2X^2+Lb_1X+L^2b_0$.

For E use the rational quartic point $(0,1)$. In general, for $w^2=a_4t^4+b_3t^3+c_2t^2+ht+e^2$ use

$$
X=\frac{2e(w+e)+ht}{t^2},\qquad
Y=\frac{(X^2-4e^2a_4)t-hX-2e^2b_3}{2e}
$$

to obtain the cubic $Y^2=X^3+c_2X^2+(hb_3-4e^2a_4)X+e^2b_3^2+a_4h^2-4e^2a_4c_2$. Here $e=1$. The verifier checks the cubic coefficients for these maps and the infinite order of the indicated points.

The section witnesses are given in [families.json](data/families.json); exact point arithmetic certifies them at $t=-3/7,1/8,287/339,29/25$ respectively.

## 5. Rank and torsion certificates

For every family the verifier checks the squarefree base polynomial, the generic section identity, the rational specialization of the section, its infinite order and exact order-ten torsion of the specialized curve. Thus all eight have rank at least one over their genus-one function fields.

For a quadratic extension $w^2=d(v)$, where $v$ denotes the respective coordinate, the rational Mordell–Weil space splits into the universal curve and its quadratic twist. The universal rank is zero. The remaining rank equals the rank of

$$
E^{d}:\quad y^2=x(x^2+A_vd\,x+B_vd^2).
$$

Here $(A_v,B_v)$ are the coefficients of the appropriate model. Apply the injective-specialization criterion of Gusić–Tadić, Theorem 1.3, to the curve with rational two-torsion. For the listed specialization, the verifier factors $B_vd^2$ and $(A_v^2-4B_v)d^2$ in $\mathbb Z[v]$ and checks that every nonconstant squarefree divisor, including possible signs and constant prime factors, takes a nonsquare value. This proves injectivity of specialization. SageMath computes the specialized rank with `proof=True` in every case.

| Family | Twist specialization | Signed divisors checked | Proven specialized rank |
| --- | --- | ---: | ---: |
| A | $u=-7$ | 60 | 1 |
| B | $u=-7$ | 60 | 1 |
| C | $u=-14$ | 60 | 1 |
| D | $t=12$ | 156 | 1 |
| E | $t=-10$ | 156 | 1 |
| F | $t=6$ | 92 | 1 |
| G | $t=-13$ | 156 | 1 |
| H | $t=-10$ | 92 | 1 |

Thus the exact rank over each genus-one function field is one. The specialized torsion certificate and the universal order-ten point give exact function-field torsion.

## 6. Infinite families of rational curves

Each parameter curve has infinitely many rational points and a nonconstant map to the rational parameter line. The target $j$-map is nonconstant. Outside finitely many excluded fibers the target curve is smooth and has exact cyclic order-ten torsion by Mazur's theorem.

A generically nontorsion point can specialize to torsion only at finitely many points on any of these bases. Indeed, by the exact torsion result it would have to satisfy $[10]P=O$, and two distinct sections of a smooth elliptic family over a curve coincide at finitely many points. Each base therefore supplies infinitely many rank-positive fibers. Nonconstant finite-degree parameter and $j$-maps give infinitely many rational isomorphism classes.

The separate [novelty comparison](NOVELTY.md) proves that these infinite sets have pairwise finite intersections and are distinct from the five tested published families.
