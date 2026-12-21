# A rational C9 family of generic rank one

**C. R. Hill · December 21, 2026**

An explicit family of elliptic curves over $\mathbb Q(z)$ has **exact generic rank one** and **exact rational torsion $\mathbb Z/9\mathbb Z$**. The construction uses a rational quartic on a cubic pencil, followed by a genus-zero lift to the marked order-nine parameter.

## The family

Set

$$
s=\frac{z^3-2z^2-z+1}{3z(z-1)},\qquad
 t=-\frac{z(z^3-2z^2+2z-2)}{2z^3-4z^2+4z-1}.
$$

The curve is

$$
E_z:\quad y^2+a xy+y=x^3,\qquad
 a=\frac{t^3-3t^2+1}{t(t-1)}.
$$

A point of order nine is

$$
T=\left(-\frac{1}{t-1},-\frac{1}{t(t-1)}\right).
$$

A section of infinite order is

$$
P=(-X,X^2/Y),\qquad
 X=\frac{2s^3+2s^2+2s+1}{(s^2+1)^2},\qquad Y=-\frac{1}{s^2+1}.
$$

The proof uses the specialization at $z=2$ and good reduction at 5 to certify the torsion and infinite-order section. A two-sided 3-isogeny descent gives the upper bound of one. The nonconstant $j$-invariant and specialization give infinitely many rational elliptic curves with rank at least one and exact C9 torsion.

This matches the [listed generic C9 lower bound of one](https://dujella.github.io/tors/generic.html), attributed to J. Badesa (2026). Equivalence with Badesa's construction remains unresolved. This entry is pending external verification.

## Check it

The [proof note](PROOF.md) gives the construction and the rank and torsion arguments. The [proof scripts](proof/) contain exact symbolic calculations and descent certificates.

With SageMath and SymPy, run from this directory

```sh
sage -python verify.py
```

The verifier checks the quartic construction, section identities, specialization, exact torsion and the two descent bounds. `SHA256SUMS` records the packet's file hashes.
