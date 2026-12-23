"""Rational function field two-isogeny descent and local quartic tests."""
import sympy as S,math,itertools as it,json
from fractions import Fraction as F
from functools import lru_cache,reduce
v=S.symbols('v');A=1-8*v+16*v*v-16*v**3+8*v**4;B=16*v**4*(v-1)**4;C=(2*v-1)**4*(8*v*v-8*v+1)
@lru_cache(None)
def sf(x):
 x=F(x);assert x
 return (-1 if x<0 else 1)*math.prod(int(p) for p,e in S.factorint(abs(x.numerator*x.denominator)).items() if e%2)
def sqrt(x):
 x=F(x)
 if x<0:return None
 a,b=math.isqrt(x.numerator),math.isqrt(x.denominator)
 return F(a,b) if a*a==x.numerator and b*b==x.denominator else None
def key(d):
 p=S.Poly(d,v);return tuple(sorted(F(x) for x in S.roots(p,v))),sf(p.LC())
def mul(k,j):return tuple(sorted(set(k[0])^set(j[0]))),sf(k[1]*j[1])
def evalp(P,r):return F(P.eval(S.Rational(r)))
def branch(k,dual):
 roots,c=k;aa,bb=map(lambda x:S.Poly(x,v),(-2*A,C) if dual else (A,B))
 base=[(2*v-1)/2,(8*v*v-8*v+1)/8] if dual else [v,v-1]
 fs=[S.Poly(g,v) for g in base]+[S.Poly(v-S.Rational(r),v) for r in roots]
 D=S.Poly(c*S.prod(v-S.Rational(r) for r in roots),v)
 unit=[];rules=[]
 for j,r in enumerate(roots):
  unit.append([F(1) if i==2+j else evalp(f,r) for i,f in enumerate(fs)])
  du=evalp(D.diff(),r);a=evalp(aa,r)*du;b=evalp(bb,r)*du*du
  delta=sqrt(a*a-4*b)
  rules.append([[F(1),b],[] if delta is None else [(-a+delta)/2,(-a-delta)/2]])
 out=[]
 for m in range(1<<len(fs)):
  cs=None
  for j,r in enumerate(roots):
   z=math.prod(unit[j][i] for i in range(len(fs)) if m>>i&1)
   cur={sf(x/z) for x in rules[j][(m>>(2+j))&1]}
   cs=cur if cs is None else cs&cur
   if not cs:break
  if cs:out.extend((m,c) for c in sorted(cs))
 return aa,bb,D,fs,out
def val(x,p):
 if not x:return 100000
 n=x.numerator;d=x.denominator;k=0
 while n%p==0:n//=p;k+=1
 while d%p==0:d//=p;k-=1
 return k
@lru_cache(None)
def sqres(p,k):return {z*z%(p**k) for z in range(p**k)}
def local(h,a,b,p,k):
 cs=[h,a,b/h];n=max(0,(-min(val(x,p) for x in cs)+1)//2);m=p**k
 h,a,c=[(x*p**(2*n)).numerator*pow((x*p**(2*n)).denominator,-1,m)%m for x in cs]
 sq=sqres(p,k)
 return any((h*z**4+a*z*z+c)%m in sq for z in range(m)) or any((h+a*z*z+c*z**4)%m in sq for z in range(0,m,p))
