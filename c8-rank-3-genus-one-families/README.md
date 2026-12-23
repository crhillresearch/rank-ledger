# Three genus-one families of rank three with cyclic order-eight torsion

**C. R. Hill · December 22, 2026**

**Status: pending review.**

Three explicit positive-rank genus-one parameter curves give elliptic curves of exact function-field rank 3 and torsion $\mathbb Z/8\mathbb Z$. Each construction gives infinitely many pairwise nonisomorphic elliptic curves over $\mathbb Q$ with rank at least 3 and exact cyclic order-eight torsion.

| Family | Rational anchor on the parameter curve | Function-field rank | Parameter Jacobian $j$-invariant |
| --- | --- | ---: | --- |
| A | $(v,z_1,z_2,z_3)=(-10/21,16/7,187/210,34/7)$ | 3 | $38316721029197689/8403273345600$ |
| B | $(v,z_1,z_2,z_3)=(409/1202,481/3606,95/601,494/1803)$ | 3 | $111284641/50625$ |
| C | $(u,z)=(-41,91)$ | 3 | $5494635636280000938001/2919621823925625$ |

Families A and B combine three independent quadratic characters of the universal elliptic curve with order-eight torsion. Family C uses a different construction, extending the first MacLeod rank-two rational family through a quadratic character transported by a deck involution. The individual point formulas are inherited from MacLeod and Dujella–Kazalicki–Peral. The new joint parameter covers, their arithmetic proofs, and the comparison of the resulting infinite sets of curves are the contributions of this entry.

The three constructions tie the existing infinite-family lower bound of 3. They are pairwise distinct and have only finitely many common isomorphism classes with each of the three tested families published in 2012 and 2021. Comparison with the 2026 constructions of Dujella–Peral–Youmbai and Naskręcki remains open. The result concerns genus-one function fields and infinite families of rational specializations.

## Materials

- [Proof and construction](PROOF.md) includes the exact parameter equations, rank and torsion arguments, and the comparison with earlier constructions.
- [Exact data](data/) contains the complete nine section coordinate formulas, parameter and fiber certificates, finite-field matrices and local descent obstructions.
- [Verifier](verify.py) recomputes the generic point identities, checks all five sample fibers, establishes positive rank of the three bases, replays the character rank bounds and verifies the branch fingerprints.

From this directory, with Python 3 and SymPy installed, run

```sh
sha256sum -c SHA256SUMS
python verify.py
```

The exact replay passed for all three families. The rank argument for the MacLeod parent uses the published exact rank-two theorem.

## Sources

- A. Dujella and J. C. Peral, [Elliptic curves with torsion group Z/8Z or Z/2Z × Z/6Z](https://arxiv.org/abs/1306.0027), §4.4.
- A. Dujella, M. Kazalicki and J. C. Peral, [Elliptic curves with torsion groups Z/8Z and Z/2Z × Z/6Z](https://arxiv.org/abs/2105.06215), §§3–5 and Theorem 1.
- A. Dujella, [generic rank and infinite-family tables](https://dujella.github.io/tors/generic.html).
- C. R. Hill, private research archive, commit `6c50da347487b53ee88f65a3963b8cf2e13a59a7`. Original certificates and descent receipts are included.
