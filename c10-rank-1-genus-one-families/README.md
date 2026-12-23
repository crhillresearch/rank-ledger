# Eight genus-one families of rank one with cyclic order-ten torsion

**C. R. Hill · December 22, 2026**

**Status: pending review.**

Eight positive-rank genus-one parameter curves yield elliptic curves of exact function-field rank one and torsion $\mathbb Z/10\mathbb Z$. Each construction gives infinitely many nonisomorphic rational elliptic curves with that torsion and rank at least one.

The four principal families consolidate the three local constructions made in October and the additional construction made in December. Four further distinct constructions from the December research catalogue are included to complete the collection. Two catalogue entries reproduce the earlier local construction classes and are counted once.

| Family | Origin | Parameter Jacobian $j$ | Function-field rank |
| --- | --- | --- | ---: |
| A | October, original quartic | $-4096/43$ | 1 |
| B | October, alternate quartic | $2097152/1971$ | 1 |
| C | October, 1324.a1 | $131072/331$ | 1 |
| D | December, reverse-square construction | $72511713/20224$ | 1 |
| E | December, additional construction | $128$ | 1 |
| F | December, additional construction | $-27648/11$ | 1 |
| G | December, additional construction | $9887924810904/103984375$ | 1 |
| H | December, additional construction | $65536/37$ | 1 |

**Comparison result.** All eight parameter Jacobians are pairwise nonisogenous over $\mathbb Q$. Each is also nonisogenous to the Atkin–Morain parameter base and all four bases in Kulesz's published Theorem 2.11. Exact good-prime point-count witnesses establish these distinctions and imply that the corresponding infinite sets of rational elliptic-curve isomorphism classes intersect only finitely.

The families tie the listed infinite-family rank lower bound of one. Publication priority remains open against Rabarison, Voznyy, Najman and Naskręcki, whose relevant exact maps were unavailable for comparison. The universal torsion model is credited to the published parametrization.

## Materials

- [Proof and equations](PROOF.md) provides the eight exact base changes, sections, positive-rank certificates and rank argument.
- [Novelty comparison](NOVELTY.md) gives the published-source comparison and the exact internal equivalences that remove duplicate constructions.
- [Exact data](data/) contains machine-readable equations, rational witnesses, and all comparison certificates.
- [Verification](verify.py) checks exact point identities, positive base rank, exact sample torsion and proven specialized ranks using SageMath. [Comparison replay](compare.py) regenerates the exact good-prime witnesses and rotation identities.

From this directory, with SageMath and SymPy installed, run

```sh
sha256sum -c SHA256SUMS
sage -python verify.py
python3 compare.py
```

All eight rank and torsion verifications passed, including independent injective-specialization upper bounds. All 40 published-base comparisons and 28 mutual comparisons passed.

## Sources

- L. Halbeisen, N. Hungerbühler, A. Shamsi Zargar and M. Voznyy, [A geometric approach to elliptic curves with torsion groups Z/10Z, Z/12Z, Z/14Z, and Z/16Z](https://doi.org/10.21857/ydkx2coje9), Theorem 3.1.
- I. Gusić and P. Tadić, [Injectivity of the specialization homomorphism of elliptic curves](https://arxiv.org/abs/1409.7189), Theorem 1.3.
- A. Dujella, [infinite families of elliptic curves with high rank and prescribed torsion](https://dujella.github.io/tors/generic.html).
- C. R. Hill, local Rank Hunter construction records, October 26–27, 2026, and private research archive, commit `0202e7398f6d905bb169c417856ec7944fad71db`, December 17, 2026.
