# A rational C2 family of exact generic rank 11

C. R. Hill — December 19, 2026

I start with the Elkies–Klagsbrun elliptic K3 family carrying rational
2-torsion and nine independent sections. Two independent norm identities
with the same quadratic character give two additional sections over a
rational quadratic base change.

The resulting one-parameter family has **exact rank 11 over Q(s)** and
torsion exactly `Z/2Z`. The parameter curve is rational, and its
nonconstant j-invariant gives infinitely many rational elliptic curves
of rank at least 11 with exact C2 torsion. Individual specializations may
have higher rank.

This rational family also provides the common rank-eleven parent of my
[seven genus-one rank-12 constructions](../c2-rank-12-genus-one-families/).
Possible equivalence with other published rank-eleven families remains
unestablished.

## Check it

The [proof note](PROOF.md) gives the parameter map, model, all eleven
section formulas, and rank and torsion arguments. The [data/](data/)
directory holds the exact parent equations, norm identities, and
arithmetic certificates.

Run the verifier from this directory with Python and SymPy:

```bash
python -m pip install -r requirements.txt
python verify.py
```

The verifier checks the parent rank, the quadratic twist rank, all
eleven section equations, the rational parameter map, and the torsion
claim. `SHA256SUMS` records the file hashes.
