# Proof: Two rationally parametrized elliptic families of rank at least eighteen and trivial torsion

*C. R. Hill, 2026*  
*Companion certificate to the archived rank-19 genus-one two-cover construction*

## Theorem

There are two explicit, nonconstant elliptic curves \(E_{4339},E_{36773}\) defined over \(\mathbb Q(u)\) such that

\[
\operatorname{rank} E_i(\mathbb Q(u))\ge18,
\qquad E_i(\mathbb Q(u))_{\mathrm{tors}}=\{O\},
\qquad i\in\{4339,36773\}.
\]

Moreover, infinitely many distinct rational specializations have trivial torsion and rank at least eighteen. **No assertion of exact rank 18 is made.**

## 1. An explicit rank-17 parent over Q(t)

Let

\[
E_t:\quad y^2=x^3+A(t)x+B(t),
\]

where \(A(t)\) and \(B(t)\) are the degree-8 and degree-12 polynomials in `data/parent-rank17.json` (respectively `jacobian_model.a4_low_to_high` and `jacobian_model.a6_low_to_high`). They are specified coefficient-by-coefficient using exact integers. Their complete display in decimal is avoided here to prevent transcription error; **the JSON and verifier are part of the statement of the explicit family**.

The file includes \(P_1,\ldots,P_{17}\), each by exact rational-function x and y coordinates. The verifier substitutes every pair into \(E_t\), constructs the canonical Shioda height matrix \(H_{17}\), and checks

\[
\Delta_{E_t}\text{ squarefree of degree }24,
\quad H_{17}>0,
\quad \det(H_{17})=1152.
\]

Since the discriminant is squarefree, all singular fibers are irreducible \(I_1\) fibers, so there are no reducible-fiber correction terms in the Shioda height pairing. It follows that \(P_1,\ldots,P_{17}\) are independent in \(E(\mathbb Q(t))\).

## 2. Explicit rational quadratic covers

Write \(t=N_i(u)/D_i(u)\), with the following pairs:

\[
\begin{array}{l|l|l}
 i&N_i(u)&D_i(u)\\\hline
4339&-15122+4040296u-35861760u^2&-33609+11434038u-79420528u^2\\
36773&-15122+4162140u+24546798u^2&-33609+13406884u+54997629u^2
\end{array}
\]

Each map is nonconstant and has degree two. More intrinsically, the covers are the rational conics

\[
\begin{aligned}
 r_1^2&=30015061720809t^2-20692173881368t+3538696407184,\\
 r_2^2&=46784549960425t^2-29557331565600t+4702049024256.
\end{aligned}
\]

The two `quadratic_basechange` JSON objects provide exact polynomial numerators \(W_i(u)\), satisfying

\[
 D_i(u)^2 q_i\big(N_i(u)/D_i(u)\big)=W_i(u)^2.
\]

Consequently, each individual cover has a free rational parameter \(u\) and function field exactly \(\mathbb Q(u)\). Their *simultaneous* cover has genus one, but no simultaneous cover is used in this theorem.

## 3. Two polynomial Weierstrass models

For each map set

\[
\begin{aligned}
 A_i(u)&=D_i(u)^8 A\big(N_i(u)/D_i(u)\big),\\
 B_i(u)&=D_i(u)^{12} B\big(N_i(u)/D_i(u)\big),\\
 E_i&:\quad Y^2=X^3+A_i(u)X+B_i(u).
\end{aligned}
\]

These are polynomial models with \(\deg A_i\le16\) and \(\deg B_i\le24\). On the open set \(D_i\ne0\), the change of fiber coordinates is \(X=D_i^4x\), \(Y=D_i^6y\). The exact coefficient identities are verified separately for both covers against the archived polynomial models.

The model in `data/cover-4339.json` lists eighteen sections, with the last labeled `forced-cover-4339`; similarly, `data/cover-36773.json` ends with `forced-cover-36773`. **Each coordinate is given exactly** as a pair of rational functions (numerator and denominator), not as a numerical point or a heuristic candidate.

## 4. Independence of the eighteen sections

Let \(G_i\) denote the 18-by-18 canonical-height Gram matrix obtained from the sections of \(E_i\), and let \(H_{17}\) be the parent's Gram matrix. The archived input asserts, and the full verifier independently recalculates using the Weierstrass group law:

\[
\begin{gathered}
\deg(\Delta_i)=48,\quad \gcd(\Delta_i,\Delta_i')=1,\\
(G_i)_{1\le a,b\le17}=2H_{17},\\
\det(G_i)=452984832>0.
\end{gathered}
\]

The positivity of \(G_i\) is checked directly (positive leading principal minors, or the positive-definiteness calculation in Sage). An independent integer-only precheck validates all leading principal minors and the determinant.

The 17-by-17 inherited block has determinant

\[
\det(2H_{17})=2^{17}\cdot1152=150994944.
\]

The Schur complement of that block is therefore

\[
\boxed{\frac{\det G_i}{\det(2H_{17})}=3>0.}
\]

This shows that the last section has positive canonical-height norm after orthogonal projection to the complement of the inherited seventeen directions. Thus all eighteen displayed sections are independent. Importantly, **this proof uses only one quadratic cover at a time** and all eighteen sections belong to \(E_i(\mathbb Q(u))\).

For our polynomial models, whose singular fibers are all \(I_1\), the exact height calculation is the one used in the original proof packet:

\[
\langle P,P\rangle=\max\bigl(\deg(\operatorname{num}x(P)),\,\deg(\operatorname{den}x(P))+2\chi\bigr),
\]

where the rational function is reduced, \(\chi=2\) for the parent and \(\chi=4\) for either degree-two pullback. Off-diagonal heights are recovered by polarization:

\[
\langle P,Q\rangle=\tfrac12\bigl(\langle P+Q,P+Q\rangle-\langle P,P\rangle-\langle Q,Q\rangle\bigr).
\]

The Sage verifier tests the discriminant and degree conditions before using this formula and recomputes **all 53 rational-function section identities** across the three models.

## 5. Trivial torsion over Q(u)

Both parameterizations map \(u=0\) to

\[
t_0=\frac{15122}{33609}.
\]

For the parent specialization \(E_{t_0}\), the reductions are smooth at \(p=31,37,59\), and a direct finite-field count gives

\[
\#E_{t_0}(\mathbb F_{31})=42,\qquad
\#E_{t_0}(\mathbb F_{37})=46,\qquad
\#E_{t_0}(\mathbb F_{59})=71.
\]

Their greatest common divisor is 1. Prime-to-\(p\) torsion injects into the group of smooth reduction; using all three primes shows that the rational torsion of \(E_{t_0}\) is trivial. At \(u=0\), the two polynomial pullback models are \(\mathbb Q\)-isomorphic to \(E_{t_0}\), since \(D_i(0)=-33609\ne0\). Torsion-specialization injectivity for the smooth characteristic-zero family then gives

\[
E_i(\mathbb Q(u))_{\mathrm{tors}}=\{O\}.
\]

This is an equality, not merely evidence that no torsion was found by search.

## 6. Infinitely many trivial-torsion specializations

Each family is nonconstant. For every integer \(u\equiv0\pmod{31\cdot37\cdot59}\), the coefficients and nonsingular fibers at the three primes have the same reductions as at \(u=0\), except at finitely many excluded denominator/discriminant poles. Hence the gcd-of-orders argument applies to these fibers, proving trivial rational torsion.

The specialization theorem applied to the eighteen independent function-field sections yields eighteen independent rational points for all but finitely many of these rational parameters. Because each nonconstant rational map \(t(u)\) has finite fibers, the resulting set includes infinitely many distinct elliptic curves over \(\mathbb Q\) (at least as parameterized fibers; no claim is made here about infinitely many nonisomorphic isomorphism classes without the usual nonisotriviality check, which can be performed from the model).

## 7. Exact replication and integrity

The three original JSON proof inputs are included in `data/` and pinned by `SHA256SUMS`. Run `python3 verify_distinction.py` for the Elkies comparison. Run `/home/chris/miniforge3/envs/sage/bin/python verify.py` for the full proof replay: all 53 point identities, discriminant and height assumptions, full height matrices, rational cover identities, and torsion certificate. Both checks passed on 11 November 2026. A conventional SageMath installation can use `sage -python verify.py`.

The proof data are exact integers and rational functions, not decimal approximations. No database, unexplained rank estimate, or external black-box rank calculation is needed beyond Sage's exact group arithmetic.

## 8. Relationship to the known record

Dujella's November 2026 table lists \(G(0)\ge18\) (Elkies, 2006) and \(C(0)\ge19\) (Elkies, 2006; Hill, 2026). This note proves two explicit **rank-at-least-18 rationally parametrized constructions**, independent of the genus-one rank-19 theorem. Section 9 proves a more precise distinction from Elkies: the **parent elliptic fibrations are not isomorphic under any rational Möbius base change**. It does not classify the *abstract* K3 surfaces, the rank-18 pullbacks, or other possible correspondences. The lower bound 18 remains a tie, not a numerical record improvement.

**References:** [Dujella family table](https://dujella.github.io/tors/generic.html); [source Rank Ledger proof packet](https://github.com/crhillresearch/rank-ledger/tree/8a0b173820c1286eb4b78f3175827d1d0e1cc22c/rank-19-genus-one-base-change).
## 9. Comparison to Elkies (2026): non-equivalent rank-17 fibrations

The author of the previously listed generic rank-at-least-18 bound is Elkies (2006). The detailed 2026 Elkies paper [arXiv:2608.25406](https://arxiv.org/abs/2608.25406) publishes a rank-17 elliptic K3 fibration with a `17 x 17` Shioda height matrix of determinant **948** (section 2.1, printed page 4). The matrix is reproduced, solely for exact arithmetic comparison, in `data/ELKIES_2026_GRAM.json`.

The present parent K3 has rank at least 17 by its positive-definite height matrix, and therefore **exactly** 17 over `Q(t)` by the standard maximum-rank bound for elliptic K3 surfaces over `Q(t)`. Elkies's published K3 also has rank exactly 17. Hence the displayed 17 generators on either surface span a finite-index sublattice of its rational Mordell–Weil group modulo torsion.

Suppose a fractional-linear base parameter change over `Q` and an elliptic-curve isomorphism identified the two fibrations. The canonical height lattices would be isometric. Two full-rank sublattices of one such lattice have discriminants differing by a **rational square**, the square of the ratio of their indices. However,

\[
\frac{\det H_{\mathrm{Hill}}}{\det H_{\mathrm{Elkies}}}
=\frac{1152}{948}=\frac{96}{79}\notin\mathbb Q^{\times2}.
\]

Indeed the denominator has `79`-adic valuation `-1`. This excludes an isomorphism of the **elliptic fibrations with their chosen base structure** via a rational degree-one parameter change. This comparison is independent of the rank-18 quadratic-cover Gram determinants.

It does **not** exclude an isomorphism of the underlying K3 surfaces that changes the elliptic fibration, an isogeny, or a relationship that appears after a nonlinear field extension. It does not by itself certify that an individual rank-18 quadratic pullback is inequivalent to every Elkies rank-18 pullback, and does not establish a new record or a new method. See `ELKIES_COMPARISON.md` and the zero-dependency checker `verify_distinction.py` for the full logic and exact inputs.

