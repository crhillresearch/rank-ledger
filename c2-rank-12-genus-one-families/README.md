# Seven C2 families of rank at least 12

C. R. Hill — December 19, 2026

I start with the Elkies–Klagsbrun elliptic K3 family carrying rational
2-torsion and nine independent sections. A quadratic norm-class collision
adds two independent sections over a rational conic, giving exact rank 11.
Seven compatible quadratic characters each add a further independent
section over a positive-rank genus-one base.

All seven constructions have **exact function-field rank 12** and torsion
`Z/2Z`. Each gives infinitely many rational elliptic curves of rank at
least 12 with exact torsion `Z/2Z`. Individual specializations may have
higher rank.

The seven are indexed constructions. Their mutual inequivalence and
possible overlap with other published families have yet to be established.

## Check it

The [proof note](PROOF.md) records all seven parameter equations and the
rank and torsion arguments. The [proof/](proof/) directory contains the
exact source equations, section coordinates, descent certificates, and
verification scripts.

Run the verifier from this directory with Python 3.12 and SymPy:

```bash
python -m pip install -r requirements.txt
python verify.py
```

The verifier reconstructs the parent and twist certificates, verifies
positive-rank parameter bases and exact torsion, and replays the two-isogeny
and second-descent rank bounds. It regenerates omitted intermediate files
in a temporary directory. `SHA256SUMS` records the packet's file hashes.
