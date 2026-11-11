# Two generic-rank-at-least-18 families with trivial torsion

**C. R. Hill · November 2026**

Two explicit elliptic curves over the *rational* function field \(\mathbb Q(u)\) have **at least 18 independent rational sections** and **trivial rational torsion**. Both result from degree-two rational base changes of a rank-17 elliptic K3 fibration. This is a result about **generic** rank, not merely infinitely many rank-18 specializations.

> **Claim:** \(\operatorname{rank} E_i(\mathbb Q(u))\ge18\) and \(E_i(\mathbb Q(u))_{\mathrm{tors}}=0\), for \(i=4339,36773\). The exact ranks are not asserted.

This construction *ties* the listed generic trivial-torsion lower bound of 18 (Elkies, 2006); it is **not a new numerical generic-rank record**. The associated parent elliptic K3 fibration is provably not a rational Möbius reparameterization of Elkies's published rank-17 fibration: their full-rank Shioda section determinants are 1152 and 948, whose ratio 96/79 is not a rational square. This **does not establish that all rank-18 pullbacks are inequivalent**; see `ELKIES_COMPARISON.md`.

## The two rational base changes

Let \(E_t:y^2=x^3+A(t)x+B(t)\) be the rank-17 parent, where the exact polynomials \(A,B\) appear in `data/parent-rank17.json`.

**Cover 4339**:

\[
t=\frac{-15122+4040296u-35861760u^2}{-33609+11434038u-79420528u^2}.
\]

**Cover 36773**:

\[
t=\frac{-15122+4162140u+24546798u^2}{-33609+13406884u+54997629u^2}.
\]

Writing each map as \(t=N_i(u)/D_i(u)\), we use the integral-polynomial Weierstrass model

\[
E_i:\quad Y^2=X^3+D_i(u)^8 A(N_i/D_i)X+D_i(u)^{12}B(N_i/D_i).
\]

All **18 section coordinate pairs** (for *each* family) and the exact **18-by-18 Shioda Gram matrices** are retained *unaltered* in the checksum-pinned original `cover-*.json` files. The extra section is the final entry of each array.

## Check the proof

The three original JSON inputs are included in `data/` and pinned by `SHA256SUMS`. From this directory, run:

```bash
python3 verify_distinction.py
/home/chris/miniforge3/envs/sage/bin/python verify.py
```

On a conventional SageMath installation, `sage -python verify.py` runs the final check. Both checks passed on 11 November 2026. The full verifier checks the 53 exact section identities, height matrices, and trivial-torsion certificate, and ends with:

```text
CERTIFIED: two nonconstant families over Q(U) with trivial torsion and generic rank >=18.
```

`PROOF.md` gives the argument. `ELKIES_COMPARISON.md` states the precise comparison with Elkies. `data/parent-rank17.json` and the two `data/cover-*.json` files hold the exact coefficients, sections, and Gram matrices. `data/ELKIES_2026_GRAM.json` holds Elkies’s published matrix; the Hill matrix is in `data/parent-rank17.json`.

## Provenance and scope

The full two-cover rank-19 construction, of which these two rational families are independent sub-constructions, was archived at:

- Repository: <https://github.com/crhillresearch/rank-ledger>
- Pinned commit: `8a0b173820c1286eb4b78f3175827d1d0e1cc22c`
- Path: `rank-19-genus-one-base-change/`
- Original proof: [PROOF.md](https://github.com/crhillresearch/rank-ledger/blob/8a0b173820c1286eb4b78f3175827d1d0e1cc22c/rank-19-genus-one-base-change/PROOF.md)

The present entry **does not** use the second square root when proving the first family's rank, or vice versa; the genus-one compositum is unnecessary here.

## Comparison references

- N. D. Elkies (2026), [*An elliptic K3 surface X/Q(t) with Mordell–Weil rank 17, I: Formulas for X and base changes of rank 18 and 19*](https://arxiv.org/abs/2608.25406), especially §2.1, p. 4 (determinant 948).
- A. Dujella, [generic-rank table](https://dujella.github.io/tors/generic.html), listing the historical Elkies (2006) generic lower bound 18.

`verify_distinction.py` checks the two 17-by-17 matrices and verifies the bundled Hill matrix against the checksum-pinned parent JSON.
