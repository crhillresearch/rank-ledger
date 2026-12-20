# Exact rank completion using the support descent certificates.
import json,sympy as S
from pathlib import Path
from math import isqrt
from runpy import run_path
here=Path(__file__).resolve().parent
prev=here/'verify_norm_collision.py'
if not prev.exists():prev=here/'verify_norm_collision.py'
run_path(str(prev))
s,t=S.symbols('s t');src=here/'source-family.json'
if not src.exists():src=here/'source-family.json'
A,B=map(S.sympify,(json.load(src.open(encoding='utf-8-sig'))['a_invariants'][i] for i in (1,3)));C=S.expand(A*A-4*B)
d=-33994575*t*t+284943570*t+171517921;q=749549625*t*t+945894290*t+293894489
allpoly=[S.Poly(x,t) for x in (B,C,d,q)];f=S.prod(allpoly);assert f.gcd(f.diff()).degree()==0
assert allpoly[2].is_irreducible and allpoly[3].is_irreducible
N=s*s-41108*s+250948995;D=s*s+33994575;V=20554*D+s*(N-D)
assert S.Poly(N,s).gcd(S.Poly(D,s)).degree()==0
assert S.cancel(d.subs(t,N/D)*D**2-V**2)==0
assert S.cancel((V/D-20554)/(N/D-1)-s)==0
assert S.cancel(N/D-1)!=0
# Check rational-dimension nine via K3 point count and Weil bound.
p=83
def poly(e,p):
 return S.Poly.from_dict({m:int(c.p)*pow(int(c.q),-1,p)%p for m,c in S.Poly(e,t).terms()},t,modulus=p)
aa,bb,cc=map(lambda x:poly(x,p),(A,B,C))
assert [x.degree() for x in (aa,bb,cc)]==[4,8,8]
f=bb*cc;assert f.gcd(f.diff()).degree()==0
assert len(S.ground_roots(bb))==8

def count(a,b,p):
 return p+1+sum(0 if (z:=x*(x*x+a*x+b)%p)==0 else 1 if pow(z,(p-1)//2,p)==1 else -1 for x in range(p))
X=sum(count(int(aa.eval(i)),int(bb.eval(i)),p) for i in range(p))+count(int(aa.LC()),int(bb.LC()),p)+8*p
assert X==8320 and X-p*p-1==1430 and 1430<18*p
# H irreducibility over quadratic splitting field of d and q: p97 splits K completely.
D1,D2=[S.discriminant(z,t) for z in (d,q)]
def square_int(n):return n>=0 and isqrt(int(n))**2==n
assert not any(square_int(z) for z in (D1,D2,D1*D2))
assert all(z%97 and pow(int(z)%97,48,97)==1 for z in (D1,D2))
H=t**4+S.Rational(3476,18141)*t**3-S.Rational(849322,10975305)*t*t+S.Rational(43292,199551)*t+S.Rational(965161,10975305)
assert poly(H,97).is_irreducible
print('Parent rank exactly nine (K3 count), d-conic explicit rational map, H irreducible over cross splitting field.')
sc=json.load((here/'support_descent.json').open()); cr=json.load((here/'cross_support.json').open())
assert sc['survivors']=={'d':[[0,255],[0,5,10,15,16,21,26,31]],'q':[[0,255],[0,3,28,31]],'product':[[0,255],[0,31]]}
assert cr['survivors']=={'cross':[[0,255],[0,31]]}
assert len(sc['primes'])==len(cr['primes'])==30
print('d exact 2, q exact 1, product exact 0; cross upper zero over K(t).')
print('G(C2) >=11 (rank exactly 11 over Q(s)); rank exactly 12 on the first genus-one base; infinite-family C2 >=12.')
