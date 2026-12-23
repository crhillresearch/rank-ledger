# Five generic families of rank at least 22 with trivial torsion

**C. R. Hill · December 22, 2026**

**Status: pending review.**

Five explicit non-isotrivial elliptic curves over the rational function field $\mathbb Q(T)$ have at least 22 independent rational sections and trivial torsion. They are obtained by choosing different auxiliary multiples in Prokhorenkov's published Diophantine-sextuple construction.

| Family | Auxiliary multiples $(n,m)$ | Degree of $j(T)$ | Generic rank lower bound | Torsion |
| --- | --- | ---: | ---: | --- |
| G22-2048 | $(2,-4)$ | 2048 | 22 | trivial |
| G22-2496 | $(-2,-4)$ | 2496 | 22 | trivial |
| G22-3072 | $(2,-5)$ | 3072 | 22 | trivial |
| G22-3456 | $(-2,-5)$ | 3456 | 22 | trivial |
| G22-4224 | $(2,-6)$ | 4224 | 22 | trivial |

Each family has exact rational-function equations for its 22 sections, plus two exact independent rank certificates using reduction modulo 5 at $T=2$ and modulo 7 at $T=3$. The good-reduction group orders give trivial torsion at these specializations and hence over the function field.

The five $j$-map degrees are distinct, and none divides another. Consequently the families are pairwise inequivalent under rational Möbius reparameterization, and none is a rational base change of another. The degrees also distinguish them from the particular published Prokhorenkov maps of degrees 1344 and 336.

These constructions tie the generic rank lower bound of 22 credited to Prokhorenkov and Naskręcki in Dujella's table as recorded on December 22, 2026. Priority remains under review, including comparison with Naskręcki's equations. The rank upper bounds are open.

## Materials

- [Proof and construction](PROOF.md) gives the explicit equations, the section recipes, the independence and torsion arguments, and the scope of the degree comparison.
- [Verification](verify.py) reconstructs the rational models and independently replays the finite-field certificates. The archived JSON receipts contain the reduced $j$-map hashes, group orders and matrix rows.
- [Checksums](SHA256SUMS) pin the archived data and replay scripts.

From this directory, with Python 3, python-flint and SymPy installed, run

```sh
sha256sum -c SHA256SUMS
python verify.py
```

For the expanded exact rational-function ordinate checks, run `python verify.py --full`. The compact default replay checks the hypotheses of the published universal identities and reconstructs all specialized points. Both routes recompute the reduced $j$-map degrees.

## Sources

- Prokhorenkov, [direct construction of rank 22 over Q(t)](https://github.com/7fff-zip/ec-misc/blob/main/rank-22-q-t/direct.md). The sextuple and universal section identities are credited to the source.
- A. Dujella, [generic rank and infinite-family tables](https://dujella.github.io/tors/generic.html).
- C. R. Hill, private research archive, commit `29ca2b1cc4367c1d23c7ffe4719801b0c629a301` (December 22, 2026). The five original receipts and auxiliary fast receipt are included with the replay materials.
