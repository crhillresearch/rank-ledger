# Comparison with Elkies's published rank-17 K3 fibration

*C. R. Hill — reproducible comparison added 11 November 2026*

## Scope of the claim

**Proved (conditional only on the cited standard rank ceiling and the pinned height certificates):** The rank-17 elliptic fibration over `Q(t)` underlying the two Hill rank-18 covers cannot be obtained from the rank-17 elliptic K3 fibration published by Noam D. Elkies in 2026 merely by a fractional-linear rational change of the base parameter and an elliptic-curve isomorphism preserving the elliptic group structure.

**Not proved:** that the two *unmarked* K3 surfaces are nonisomorphic; that there is no more complicated correspondence or isogeny; that either individual Hill rank-18 quadratic pullback is inequivalent to **every** previously known rank-18 family; that the generic rank equals 18; or that rank 18 constitutes a new numerical record. In particular, **do not describe the quadratic-base-change method as new**.

## Published comparison source

Noam D. Elkies, *An elliptic K3 surface X/Q(t) with Mordell–Weil rank 17, I: Formulas for X and base changes of rank 18 and 19*, arXiv:2608.25406, submitted 26 August 2026.

- Official abstract and paper: <https://arxiv.org/abs/2608.25406>
- PDF: <https://arxiv.org/pdf/2608.25406>
- Theorem 4 and section 2.1 give Elkies's rank-17 fibration.
- The printed page **4**, immediately following equation (2), displays a `17 x 17` Shioda height-pairing matrix and states its determinant is **948**.
- The full matrix, transcribed without rounding, is stored in `data/ELKIES_2026_GRAM.json`, so its determinant can be recomputed locally rather than accepted from a quotation. The Hill parent matrix is in the checksum-pinned `data/parent-rank17.json`.

The Hill data come from the immutable Rank Ledger source commit `8a0b173820c1286eb4b78f3175827d1d0e1cc22c`, `rank-19-genus-one-base-change/data/parent-rank17.json`, with the SHA-256 pin in `SHA256SUMS`.

| Arithmetic invariant | Elkies (2026) | Hill (2026) |
|---|---:|---:|
| Rank over `Q(t)` | 17 | 17 |
| Rank-17 section Gram determinant | `948` | `1152` |
| Ratio (Hill / Elkies) | | `96/79` |
| Rank-18 quadratic base changes | Established | Two certified explicit covers |

## Proposition: the rank-17 fibrations are not isomorphic over Q(t) up to base PGL2(Q)

Let `E_E` and `E_H` denote the two K3 elliptic fibrations over `Q(t)` with chosen zero sections. Suppose there were a degree-one base automorphism `t -> (at+b)/(ct+d)` over `Q` and a generic-fiber elliptic-curve isomorphism between the corresponding fibrations. The Shioda canonical height pairing is invariant under such an isomorphism and degree-one base change.

Both rational Mordell–Weil groups have free rank **17**. Elkies proves the rank 17 in his Theorem 4, using the known universal `rank < 18` bound for elliptic K3 surfaces over `Q(t)`; Hill's seventeen independent sections and the same ceiling give rank 17 for his parent. Therefore the two displayed sets of 17 independent sections are full-rank sublattices of their respective groups, each with finite index in the free Mordell–Weil lattice. If the isomorphism existed, there would be one common intrinsic Gram determinant `D` and positive integer indices `m,n` with

`det(H_H) = m^2 D`, `det(H_E) = n^2 D`.

Hence `det(H_H)/det(H_E) = (m/n)^2` must be the square of a nonzero rational number. But

\[
\frac{\det(H_H)}{\det(H_E)}=\frac{1152}{948}=\frac{96}{79},
\]

which is not a square in `Q` (its `79`-adic valuation equals `-1`). Contradiction.

**Conclusion:** the two elliptic fibrations are not equivalent under rational Möbius reparametrization of the base and elliptic-curve isomorphism of the generic fibers. This is stronger than merely observing different polynomial coefficients; it relies on an invariant of full-rank Mordell–Weil sublattices. It does **not** decide the isomorphism class of the abstract K3 surfaces without fibration or possible identifications only after nonlinear base changes.

## Reproduce the calculation

Run `python3 verify_distinction.py`. It checks the exact 17-by-17 matrices, independently calculates their integer determinants by Bareiss elimination, reads the Hill matrix directly from the checksum-pinned parent JSON, and tests that the determinant quotient is not a rational square. Run `/home/chris/miniforge3/envs/sage/bin/python verify.py` for the full rank-18 theorem.

## Context of the existing record

Andrej Dujella's table of generic ranks <https://dujella.github.io/tors/generic.html> credits **Elkies (2006)** with the bound `G(0) >= 18`. Elkies's detailed 2026 manuscript records the rank-17 K3 and rank-18/19 base-change constructions. This entry ties the known generic rank bound using a rank-17 parent fibration demonstrably inequivalent in the precise sense proved above; **it does not improve the listed lower bound or establish complete originality of the rank-18 cover families**.
