import json,sys
from pathlib import Path
import sympy as S
from math import gcd
m=S.symbols('m')
for k in ('01','02','12'):
 d=json.load(open(f'support_{k}.json'));P=lambda v:S.Poly.from_list(v,m,domain=S.ZZ);a,b,h=[P(d[z]) for z in 'abh'];assert a**3-27*b==h and a.degree()==390 and b.degree()==h.degree()==1170 and a.content()==h.content()==1 and b.content()==8 and a.gcd(b).degree()==0
 f0=S.Poly(m**3-3*m*m-4*m+13,m,domain=S.ZZ);assert b.rem(f0).is_zero and a.eval(0)%13!=0 and f0.eval(0)%13==0 and f0.diff().eval(0)%13!=0 and pow(3,3,13)==1 and pow(3,4,13)!=1
 n=h.degree();poss=set(range(n+1));sp=poss.copy()
 for line in open(f'ddf_{k}.log'):
  p,s,*ds=line.split();p=int(p);assert S.isprime(p)
  if s!='degrees':continue
  ds=list(map(int,ds));assert sum(ds)==n;v={0}
  for z in ds:v|={i+z for i in v}
  poss&=v
  if p%3==1:sp&=v
 assert poss=={0,n} and n//2 not in sp
 rows=json.load(open(f'rows_{k}.json'));basis={}
 for p,t,row in rows:
  assert S.isprime(p) and p%3==1 and h.eval(t)%p==0 and h.diff().eval(t)%p!=0 and a.eval(t)%p!=0 and b.eval(t)%p!=0
  fs=[P(f) for f in json.load(open(f'factors_{k}.json'))];z=next(z for z in range(2,p) if pow(z,3,p)==1);powers=[1,z,z*z%p];assert row==[powers.index(pow(int(v)%p,(p-1)//3,p)) for v in [2]+[f.eval(t) for f in fs]]
  w=row[:]
  for j in range(len(w)):
   if not w[j]:continue
   if j in basis:w=[(x-w[j]*y)%3 for x,y in zip(w,basis[j])]
   else:basis[j]=[x*pow(w[j],-1,3)%3 for x in w];break
 assert len(fs)+1-len(basis)==8
 print(k,'exact upper 7; dual nodal residue a(0)',a.eval(0)%13,'F3 rows',len(basis),flush=True)
