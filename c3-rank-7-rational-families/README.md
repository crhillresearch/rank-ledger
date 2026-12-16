# Rational C3 families of generic rank seven

**C. R. Hill · December 2026**

Fourteen explicit rational parameterizations give elliptic curves over
\(\mathbb Q(m)\) with **exact generic rank seven** and **exact rational torsion
\(\mathbb Z/3\mathbb Z\)**. Each is a nonconstant one-parameter family.
The fourteen are a count of parameterizations. Three of them (G7-02,
G7-04, G7-06) are equivalent after rational changes of parameter; other
equivalences have not been resolved.

## The families

All use the Tate equation

\[
E_{m,T}:\quad y^2+a(m,T)xy+b(m,T)y=x^3,
\]

with \(a,b\) given explicitly in [PROOF.md](PROOF.md). For each row in
[the catalogue](data/catalogue.json), `proof/` reconstructs a nonconstant
rational map \(T=T_i(m)\), checks seven sections, and computes the matching
rank and torsion certificates. The map degrees range from 56 to 194;
coefficient arrays are retained in `proof/` where expansion is practical.

The [proof note](PROOF.md) gives the mathematical argument. The `proof/`
directory holds the exact data and code used for the fourteen cases:
the parent sections, rational graph reconstructions, reduction quotient
matrices, local 3-isogeny rows, and modular irreducibility certificates.
`SHA256SUMS` pins every packet file.

## Check it

With Python 3, the packages in `requirements.txt`, and a C++17 compiler,
run from this directory:

```sh
python verify.py
```

This reconstructs and checks all fourteen lower and upper rank certificates,
including exact torsion and the known equivalence identities. It can take
several minutes. `python verify.py --quick` checks the fourteen rank-seven
specialization certificates without rerunning the upper-bound descents.

The construction ties the [listed generic C3 bound of seven](https://dujella.github.io/tors/generic.html).
Priority and equivalence with other published rank-seven families require
separate comparison; this packet makes no claim of a new numerical record.
