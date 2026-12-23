"""Exact comparison of parameter curve isogeny classes and known rotations."""
import json
from itertools import combinations
from pathlib import Path
import sympy as s

ROOT=Path(__file__).resolve().parent
u,t=s.symbols("u t")
rows=json.loads((ROOT/"data/families.json").read_text())
curves={}
for row in rows:
    d=s.sympify(row["d"])
    if row["parameter"]=="u":
        d=s.cancel(t**4*d.subs(u,1-1/t))
    curves[row["name"]]=s.expand(d)

published={
    "Atkin-Morain":4*t**4-20*t**3+20*t*t-8*t+1,
    "Kulesz E1":(t-2)*(t+1)*(t*t-5*t+2),
    "Kulesz E2":2*t**3+2*t*t+2*t+1,
    "Kulesz E3":(1-3*t-4*t*t+4*t**3)*(t+1),
    "Kulesz E4":5*t**4+8*t**3+12*t*t+12*t+4,
}
archive={name:s.Poly.from_list(v,t).as_expr() for name,v in
         json.loads((ROOT/"data/catalogue-comparison.json").read_text()).items()}


def j(q):
    a,b,c,d,e=[s.expand(q).coeff(t,i) for i in (4,3,2,1,0)]
    I=12*a*e-3*b*d+c*c
    J=72*a*c*e+9*b*c*d-27*a*d*d-27*b*b*e-2*c**3
    assert 4*I**3!=J**2
    return str(s.factor(6912*I**3/(4*I**3-J**2)))


def count(q,p):
    f=s.Poly(q,t)
    lc=int(f.LC())
    if int(s.discriminant(q,t))%p==0 or lc%p==0:
        return None
    def chi(a):
        return 0 if a%p==0 else 1 if pow(a%p,(p-1)//2,p)==1 else -1
    return sum(1+chi(int(f.eval(k))) for k in range(p)) + (
        1 if f.degree()%2 else 1+chi(lc))


def witness(q,r):
    for p in map(int,s.primerange(3,200)):
        a,b=count(q,p),count(r,p)
        if a is not None and b is not None and a!=b:
            return [p,a,b]
    return None


def squareclass(expr):
    n,d=s.fraction(s.cancel(expr))
    c,fs=s.factor_list(n*d,t)
    c=int(c)
    return s.expand(s.sign(c)*s.prod(p**(k%2) for p,k in s.factorint(abs(c)).items())
                    *s.prod(f for f,k in fs if k%2))


def rotation(k):
    result=t
    for _ in range(k):
        result=s.cancel(1/(2*(1-result)))
    return result


def main():
    A=2*(2*t*t-2*t+1)*(4*t**4-12*t**3+6*t*t+2*t-1)
    B=(2*t-1)**5*(4*t*t-2*t-1)
    r=rotation(1)
    assert rotation(4)==t
    assert s.cancel(A.subs(t,r)+2*A/(16*(1-t)**6))==0
    assert s.cancel(B.subs(t,r)-(A*A-4*B)/(256*(1-t)**12))==0
    f=(2*t-1)/(2*t)
    z=(1-t)/(2*t-1)
    assert s.cancel(published["Atkin-Morain"].subs(t,f)-archive["atkin-morain"]/(4*t**4))==0
    assert s.cancel(published["Kulesz E3"].subs(t,z)-archive["kulesz-rotation"]/(2*t-1)**4)==0
    exact_matches={}
    for label,q in curves.items():
        matches=[]
        for name,p in archive.items():
            for k in range(4):
                if squareclass(q.subs(t,rotation(k)))==squareclass(p):
                    matches.append([name,k])
        exact_matches[label]=matches
    assert ["A-equivalent",3] in exact_matches["A"]
    assert ["B-equivalent",0] in exact_matches["B"]
    assert not exact_matches["C"] and not exact_matches["D"]

    comparisons={label:{name:witness(q,p) for name,p in published.items()}
                 for label,q in curves.items()}
    assert all(w for group in comparisons.values() for w in group.values())
    pairwise={a+"/"+b:witness(curves[a],curves[b]) for a,b in combinations(curves,2)}
    assert all(pairwise.values())
    archive_comparisons={label:{name:witness(q,p) for name,p in archive.items()}
                         for label,q in curves.items()}
    for label,group in archive_comparisons.items():
        for name,w in group.items():
            assert w or any(match[0]==name for match in exact_matches[label])
    out=dict(base_j={k:j(q) for k,q in curves.items()},
             published_j={k:j(q) for k,q in published.items()},
             distinct_from_published=comparisons,pairwise=pairwise,
             prior_archive=archive_comparisons,exact_matches=exact_matches)
    path=ROOT/"data/novelty-certificate.json"
    if path.exists():
        assert json.loads(path.read_text())==out
    else:
        path.write_text(json.dumps(out,indent=2)+"\n")
    for k in curves:
        print(k, "j =", out["base_j"][k], "archive matches:",exact_matches[k])
    print("PASS: 40 published-base and 28 mutual nonisogeny witnesses")


if __name__=="__main__":
    main()
