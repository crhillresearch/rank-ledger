# Comparison with published and earlier constructions

**C. R. Hill · December 22, 2026**

## 1. Published comparison

Dujella's table, consulted during preparation on December 23, 2026, lists the C10 infinite-family lower bound as one, crediting Atkin–Morain (1993), Kulesz (1998), Rabarison (2008), Voznyy (2021), Najman (2026), and Naskręcki (2026). Its generic rational-function-field lower bound is zero. The present constructions tie the infinite-family bound. [Table and references](https://dujella.github.io/tors/generic.html).

The five accessible published parameter equations used for exact comparison are the quartic in Atkin–Morain §3.5 and the four curves in Kulesz §2.11, Theorem 2.11. With parameter $z$, their square conditions are

| Published family | Polynomial whose square root defines the base |
| --- | --- |
| Atkin–Morain | $4z^4-20z^3+20z^2-8z+1$ |
| Kulesz E1 | $(z-2)(z+1)(z^2-5z+2)$ |
| Kulesz E2 | $2z^3+2z^2+2z+1$ |
| Kulesz E3 | $(1-3z-4z^2+4z^3)(z+1)$ |
| Kulesz E4 | $5z^4+8z^3+12z^2+12z+4$ |

Sources are [Atkin–Morain, Math. Comp. 60 (1993), 399–405, §3.5](https://doi.org/10.1090/S0025-5718-1993-1140645-1) and [Kulesz, Acta Arith. 108 (2003), 339–356, §2.11](https://www.impan.pl/shop/en/publication/transaction/download/product/82638). Kulesz's 1998 thesis remains a separate source; the comparison covers the four explicit published equations.

For each pair, find an odd prime $p$ at which both branch polynomials retain their degree and are squarefree. For a genus-one double cover $w^2=d(v)$ the group order is obtained by summing the quadratic character of $d(v)$ over $\mathbb F_p$, adding one rational point at infinity for degree three or $1+\chi(\operatorname{lc}(d))$ points at infinity for degree four. Unequal good-reduction point counts prove that the Jacobians cannot be isogenous over $\mathbb Q$.

The following entries give a witness prime and the respective two group orders $(p,N_{\mathrm{Hill}},N_{\mathrm{published}})$.

| Family | Atkin–Morain | Kulesz E1 | Kulesz E2 | Kulesz E3 | Kulesz E4 |
| --- | --- | --- | --- | --- | --- |
| A | (5,10,8) | (7,8,10) | (3,6,5) | (3,6,5) | (3,6,4) |
| B | (11,12,7) | (7,12,10) | (7,12,10) | (7,12,9) | (7,12,6) |
| C | (5,9,8) | (5,9,10) | (3,6,5) | (3,6,5) | (3,6,4) |
| D | (5,9,8) | (5,9,10) | (7,11,10) | (7,11,9) | (7,11,6) |
| E | (11,10,7) | (5,8,10) | (3,6,5) | (3,6,5) | (3,6,4) |
| F | (5,9,8) | (5,9,10) | (3,7,5) | (3,7,5) | (3,7,4) |
| G | (7,13,12) | (7,13,10) | (7,13,10) | (7,13,9) | (7,13,6) |
| H | (5,10,8) | (7,11,10) | (5,10,9) | (5,10,9) | (3,5,4) |

The same calculation gives good-prime differences for all 28 pairs among the eight parameter curves. See [novelty-certificate.json](data/novelty-certificate.json).

Any common infinite set of rational target curves would supply infinitely many rational points on the fiber product of the two parameter curves over the $j$-line. A normalized component dominating both bases cannot have genus zero. If it had genus one with a rational point, the nonconstant maps to the two genus-one bases would give isogenies after translation, contradicting their nonisogeny. Each component contributing infinitely many rational points would consequently have genus greater than one, contradicting Faltings' theorem. Thus the families have only finitely many common rational isomorphism classes, both among themselves and with the five specified published constructions.

## 2. Internal comparison and duplicate removal

The local and research models are related by $u=1-1/t$ with the target scaling established in the proof. In the research coordinate set

$$
\rho(t)=\frac1{2(1-t)}.
$$

The map has order four. Substitution transforms the universal model into its 2-isogenous dual, up to rational coordinate scaling.

For family A let $g_A(t)=t^4F_A(1-1/t)=4t^4-16t^3+16t^2-6t+1$. The older catalogue also contains the signed quartic $d_A(t)=-4t^4+12t^3-8t^2+1$. Exactly,

$$
g_A(\rho^3(t))=\frac{d_A(t)}{4t^4}.
$$

Hence those parameter bases are isomorphic, and their associated target curves are related by the 2-isogeny rotation. They have the same rank-bearing construction up to that equivalence. Both rank-one parameterizations are retained in the comparison record but counted as one class.

Family B satisfies

$$
t^4F_B(1-1/t)=20t^4-16t^3+4t^2+2t-1,
$$

which is the identical signed branch polynomial of another earlier catalogue entry after the target coordinate change. Family C has a good-prime mismatch against every earlier catalogue base. Family D likewise has a mismatch against every earlier catalogue base. Two further pairs of catalogue entries within the E and F classes match by an even rotation. The catalogue also contained two explicit rediscoveries of Atkin–Morain and Kulesz and an inherited Daley control; those do not contribute to the eight classes.

This produces eight pairwise nonisogenous parameter-base classes from the local and research constructions, including all three installed local families and the additional December reverse-square family. The independently found variants of A and B preserve their October provenance. The machine-readable [catalogue comparison](data/catalogue-comparison.json) and [comparison replay](compare.py) verify the exact squareclass identities.

## 3. Unresolved published priority

The following sources were sought again during the comparison.

- Rabarison's [2008 doctoral thesis](https://theses.fr/2008CAEN2035) and the related 2009 LMNO internal report are cited by Dujella. The relevant rational C10 rank-one construction equations were not obtained. His accessible [2010 article](https://doi.org/10.4064/aa144-1-3) treats torsion on quadratic fields and does not supply the missing comparison.
- Voznyy's 2021 personal communication is cited by Dujella. The accessible [Halbeisen–Hungerbühler–Shamsi Zargar–Voznyy paper](https://doi.org/10.21857/ydkx2coje9) supplies the universal C10 model and positive-rank C12 constructions; the precise C10 equation credited to Voznyy remains unavailable.
- Najman and Naskręcki are both credited in the current table. Searches of published papers, preprints and indexed research repositories did not retrieve the exact C10 parameter maps supporting their 2026 lower bounds.

The eight families are distinct from the five explicitly checked published models and from one another in the precise sense proved above. Their historical priority against the other credited constructions remains open. The absence of exact equations is a limitation of the comparison.
