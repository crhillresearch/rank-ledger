# Second descent for families 6 and 7

C. R. Hill — December 19, 2026

## 1. The remaining q character

For δ=q and h=normalized dual mask9, a point in this Kummer class entails M,n in Q(t) satisfying
```
Z=h M²−Aδ,   Z²−h n²=4Bδ².
```
The norm curve w²=h has two rational branch points r,s. Use z=w/(t−r), κ=LC(h), t=(r z²−κ s)/(z²−κ), D=z²−κ. Then P=D⁶(Z+w n) satisfies P(z)P(−z)=F(z), a fixed degree24 polynomial. At a place not dividing F, if P has a pole away from D, the pole order is even: Z=hM²−Aδ dominates and either P or its conjugate has the same pole order as Z (the other is determined by the fixed norm). At D=0 the t-infinity norm has degree12 and low-degree Z,n give both valuations −6 before multiplying by D⁶; if M has greater pole, its dominant degree 2+2deg M is even and the conjugate order follows from the norm. The same parity argument applies at F zeros: allocations at each conjugate factor pair need only their valuations mod 2, with sum the exponent of F; at self-conjugate factors the norm fixes the valuation. A branch r or s forbids a pole of M by the norm (nonzero there and unequal parity of the two terms). Thus Z=−Aδ there.

Choose polynomial norm reference P0 by distributing F exponents between conjugate factors, with parity matching P. Each exponent allocation is nonnegative (at exponent two the choices are 0,1,2). At the branch z=0 choose the sign to match P. The ratio has even divisor on P¹ and value 1 at z=0; it is a rational square g². Its norm is 1, and N(g)=+1 from the branch value. At the other branch z=∞ this forces ratio 1 as well; therefore the polynomial reference obeys both branch values. Hilbert 90 gives g=(U+wV)/(U−wV), for U,V∈Q(t), also covering g=−1 by U=0. The replay `quadratic_parity_classes.py` verifies 384 admissible allocations and 256 parity classes for each q; 192 sign-normalized polynomial seeds plus conjugates cover precisely those classes.

Write P0=Z0+w n0 (before clearing D⁶) and R=(Z0+Aδ)/h. A section requires
```
Y²=R(U²−hV²)²+8Z0 U² V²+4n0 U V(U²+hV²).
```
This equation has no rational point for any reference. At an original simple B root b, put j=Z0(b)/n0(b), so j²=h(b). The specialization factors as (U+jV)² [R(U−jV)²+4n0 UV]. If U+jV≠0 at b after normalizing U,V to have minimum valuation zero, the bracket must be a rational square. Its parameter conic is excluded when the Hilbert symbol (R, (4n0−2jR)²−4h R²) is −1. If U+jV=0, the root cannot be evaded at the node: in Q((t−b)) lift j to the formal square root of h; at U=−j(t)V the RHS equals 8h(Z0−j(t)n0)V⁴, of valuation exactly 1 because the norm 4Bδ² has a simple zero, and the other conjugate is a unit. The derivative in U vanishes modulo t−b, so any U congruent to the node has the same odd valuation. Impossible for a square. All 384 reference seeds failed at a specified b and rational local place. The independent verifier replays their exact Hilbert symbols. This excludes *arbitrary rational* U,V, not just those of bounded degree. Thus both q twists have exact rank1 by the inherited 2-isogeny support bounds and known mask6.

## 2. Divisor descent for the product character

Here δ=dq, h is the normalized product of all four rational linear C factors; the norm curve G:w²=h is genus one with rational branch points r0,r1,r2,r3 (−31/115, −55/139, −55/219, −439/795) and full rational 2-torsion on its Jacobian. Choose a polynomial norm reference Z0+w n0 from the polynomial norm allocation satisfying the same norm and Z0=−Aδ at branch points. For any putative solution, the ratio to the reference has norm1. Its odd divisor valuations can occur only at the conjugate pairs over the eight simple B roots and over the split quadratic d; q is inert on this norm curve, so its valuation is fixed by the norm. At branch points ratio is 1; at infinities the parity is even: the norm has degree16, and either Z has degree >8 with even dominant pole order or both conjugates have order 8. At other places poles have even order by dominance of h M² as above. This leaves 9 toggle bits. The following functions account for every possible parity, including possible nontrivial unramified square classes on G:

* normalize each f(t) in {t−b for B roots b, d(t)} by f(r0); choose any subset;
* compensate odd total degree by 1/((t−r1)/(r0−r1));
* multiply by either/both of the two independent branch quotients ((t−rj)/(r0−rj))/((t−r1)/(r0−r1)), j=2,3.

After matching the odd divisor, the remaining divisor is twice a degree-zero divisor representing a 2-torsion class in Pic(G); the two branch quotients exhaust this group. After adjusting by them the quotient is a rational square up to constant. Its value 1 at r0 normalizes the constant to a square. This proves completeness of all 2048 classes k, not merely a choice of polynomial multipliers. We have P/P0=k g², N(g)=1/k (sign fixed at r0). With g=(U+wV)/W this implies
```
W²=k(U²−hV²),
Y²=k(R U²+2n0 UV+(Z0−Aδ)V²),  R=(Z0+Aδ)/h.
```
At a branch with m=ord_(t−r)k, the unit k0(-h'(r))^m must be square (norm uniformizer). Exactly 256 candidates survive this exact branch gate (torsion index zero, even subset of B). For each q, every one fails the simultaneous quadratic square test over a specified Q_p at a smooth rational specialization; normalize both forms by separate even powers of p, enumerate both primitive projective charts mod p^k. All 512 failures independently replayed using exact k(t), not merely squareclass representatives. The compact certificate stores each witness index, t,p,k. Consequently E^(dq) has rank0 for both q. The original fields therefore have exact rank 9+2+1+0=12 and inherited exact C2.
