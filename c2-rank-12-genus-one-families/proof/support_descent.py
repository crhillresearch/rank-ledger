"""the construction: finite residue necessary conditions for function-field 2-isogeny descent."""
import sympy as S
import itertools,json
from pathlib import Path
from sympy.utilities.exceptions import SymPyDeprecationWarning
import warnings
warnings.filterwarnings('ignore',category=SymPyDeprecationWarning)
here=Path(__file__).resolve().parent
t=S.Symbol('t')
p0=here/'source-family.json'
if not p0.exists():p0=here/'source-family.json'
source=json.loads(p0.read_text(encoding='utf-8-sig'))
A,B=[S.sympify(source['a_invariants'][i]) for i in (1,3)]
C=S.expand(A*A-4*B)
q1=-33994575*t*t+284943570*t+171517921
q2=749549625*t*t+945894290*t+293894489
B_roots=[S.Rational(-5,24),S.Rational(-105,134),S.Rational(-37,67),S.Rational(23,3),S.Rational(-1,4),S.Rational(-63,353),S.Rational(-84,149),S.Rational(3,23)]
C_roots=[S.Rational(-31,115),S.Rational(-55,139),S.Rational(-55,219),S.Rational(-439,795)]
H=t**4+S.Rational(3476,18141)*t**3-S.Rational(849322,10975305)*t**2+S.Rational(43292,199551)*t+S.Rational(965161,10975305)
assert S.cancel(B/S.prod(t-r for r in B_roots))==S.Poly(B,t).LC()
assert S.cancel(C/(H*S.prod(t-r for r in C_roots)))==S.Poly(C,t).LC()
f=S.Poly(B*C*q1*q2,t);assert f.gcd(f.diff()).degree()==0
assert S.Poly(q1,t).is_irreducible and S.Poly(q2,t).is_irreducible
def modpoly(expr,p):
    pol=S.Poly(expr,t)
    return S.Poly.from_dict({m:int(S.numer(c))*pow(int(S.denom(c)),-1,p)%p for m,c in pol.terms()},t,modulus=p)
def char_at(g,h,p):
    v=int(h.resultant(g))%p
    assert v
    return 1 if pow(v,(p-1)//2,p)==1 else -1
def bit(v,p):
    v=int(v)%p
    assert v
    return int(pow(v,(p-1)//2,p)==p-1)
def lin(r,p):return modpoly(t-r,p)
def screen_group(p, roots, dual, alive):
    a,b,c=map(lambda x:modpoly(x,p),(A,B,C))
    if dual:a,b,c=-2*a,c,16*b
    gs=[S.Poly(1,t,modulus=p) for _ in roots]
    for i,rs in enumerate(roots):
        for r in rs:gs[i]*=lin(r,p)
    d=S.prod(gs)
    t0=1
    scale=int(d.eval(t0))%p
    assert scale
    d=d.mul_ground(scale)
    gens=([lin(z,p) for z in C_roots]+[modpoly(H,p)] if dual else [lin(z,p) for z in B_roots])+gs
    opposite=B_roots if dual else C_roots
    anchor=lin(opposite[0],p)
    anchorbits=sum((char_at(g,anchor,p)==-1)<<j for j,g in enumerate(gens))
    opp=[lin(z,p) for z in opposite[1:]]
    if not dual:opp += [f.monic() for f,e in modpoly(H,p).factor_list()[1]]
    rows=[sum((char_at(g,h,p)==-1)<<j for j,g in enumerate(gens)) ^ (anchorbits if h.degree()%2 else 0) for h in opp]
    checks=[]
    sq={i*i%p for i in range(1,p)};ns=next(i for i in range(2,p) if i not in sq)
    for k,rs in enumerate(roots):
      i=len(gens)-len(roots)+k
      for root in rs:
        h=lin(root,p)
        vals=[int(g.eval(root))%p if j!=i else int(g.exquo(h).eval(root))%p for j,g in enumerate(gens)]
        du=int(d.exquo(h).eval(root))%p
        a1=int(a.eval(root))*du%p;b2=int(b.eval(root))*du*du%p
        allow=[]
        for m in (0,1):
            for sig,u in enumerate([1,ns]):
                if m==0:ok=u in sq or b2*pow(u,-1,p)%p in sq
                else:ok=any((u*z*z+a1*z+b2*pow(u,-1,p))%p==0 for z in sq)
                if ok:allow.append((m,sig))
        bits=sum(bit(v,p)<<j for j,v in enumerate(vals))^anchorbits
        checks.append((i,bits,allow))
    survivors=[m for m in alive if all((m&row).bit_count()%2==0 for row in rows) and all(((m>>i)&1,(m&row).bit_count()%2) in allowed for i,row,allowed in checks)]
    return survivors,dict(rows=rows,checks=checks)
assert modpoly(H,97).is_irreducible
assert all(pow(int(S.discriminant(z,t))%97,48,97)==1 for z in (q1,q2))
cases={'d':1,'q':1,'product':2}
alives={k:[list(range(1<<(8+n))),list(range(1<<(5+n)))] for k,n in cases.items()}
records=[]
for p0 in S.primerange(7,3000):
 p=int(p0)
 try:a,b,c,g,h=map(lambda x:modpoly(x,p),(A,B,C,q1,q2))
 except ValueError:continue
 if [z.degree() for z in (a,b,c,g,h)]!=[4,8,8,2,2]:continue
 f=b*c*g*h
 if f.gcd(f.diff()).degree() or g.eval(1)*h.eval(1)%p==0:continue
 rr=[sorted(int(i)%p for i in S.ground_roots(z)) for z in (g,h)]
 if not all(len(r)==2 for r in rr):continue
 prev={k:[len(x) for x in v] for k,v in alives.items()}
 for k,gr in [('d',[rr[0]]),('q',[rr[1]]),('product',rr)]:
  for dual in (0,1):alives[k][dual],_=screen_group(p,gr,dual,alives[k][dual])
 counts={k:[len(x) for x in v] for k,v in alives.items()}
 if counts!=prev:print(p,counts,flush=True)
 records.append(p)
 if len(records)>=30:break
print('primes',records,'survivors',alives,flush=True)
json.dump({'primes':records,'survivors':alives},open('support_descent.json','w'),indent=2)
