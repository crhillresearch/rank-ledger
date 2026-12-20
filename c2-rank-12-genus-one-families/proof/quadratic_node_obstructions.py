"""Second-descent t-adic node obstruction at each original simple B root."""
import json, sympy as S
from fractions import Fraction as F
from pathlib import Path
from collections import Counter
here=Path(__file__).resolve().parent;t=S.Symbol('t');src=here/'source-family.json'
if not src.exists():src=here/'source-family.json'
A,B=map(S.sympify,(json.load(open(src,encoding='utf-8-sig'))['a_invariants'][i] for i in (1,3)));C=S.factor(A*A-4*B)
br=[S.Rational(x) for x in ('-5/24','-105/134','-37/67','23/3','-1/4','-63/353','-84/149','3/23')]

def co(ex):return tuple(F(int(c.p),int(c.q)) for c in S.Poly(ex,t).all_coeffs())
def ev(f,x):
 z=F(0)
 for c in f:z=z*x+c
 return z

def vp(n,p):
 v=0
 while n%p==0:n//=p;v+=1
 return v,n

def vpunit(x,p,mod):
 v,u=vp(x.numerator,p);w,z=vp(x.denominator,p)
 return v-w,u*pow(z,-1,mod)%mod

def hilbert(a,b,p):
 if p==0:return -1 if a<0 and b<0 else 1
 if p==2:
  v,u=vpunit(a,p,8);w,z=vpunit(b,p,8);return -1 if ((u-1)*(z-1)//4+v*(z*z-1)//8+w*(u*u-1)//8)%2 else 1
 v,u=vpunit(a,p,p);w,z=vpunit(b,p,p)
 if v==0 and w==0:return 1
 e=v*w*((p-1)//2)+w*(pow(u,(p-1)//2,p)==p-1)+v*(pow(z,(p-1)//2,p)==p-1)
 return -1 if e%2 else 1

seeds=json.load(open('quadratic_norm_references.json'));out=[];survivors=[];PS=[0]+list(map(int,S.primerange(2,1000)));af=co(A);bf=co(B)
for i,rec in enumerate(seeds):
 h,q,Z,n=map(S.sympify,(rec['h'],rec['q'],rec['Z'],rec['n']));R=S.Poly(S.cancel((Z+A*q)/h),t).as_expr();fs=[co(x) for x in (h,q,Z,n,R)]
 fail=None
 for r in br:
  r=F(int(r.p),int(r.q));assert ev(bf,r)==0
  hr,qr,zr,nr,rr=[ev(f,r) for f in fs];ar=ev(af,r);assert nr and zr and ar and qr and hr and zr*zr==hr*nr*nr
  j=zr/nr;assert j*j==hr
  if not rr:continue
  bb=4*nr-2*j*rr;cc=hr*rr;delta=bb*bb-4*rr*cc;assert delta!=0
  for p in PS:
   if hilbert(rr,delta,p)==-1:
    fail={'seed':i,'candidate':rec['i'],'B_root':str(r),'R':str(rr),'linear':str(bb),'constant':str(cc),'discriminant':str(delta),'place':'real' if p==0 else p};break
  if fail:break
 if fail:out.append(fail)
 else:survivors.append(i)
 if i%32==0:print('tested',i+1,'excluded',len(out),'survivors',len(survivors),flush=True)
print('RESULT',len(out),'remain',len(survivors),Counter(seeds[i]['i'] for i in survivors),flush=True)
json.dump({'excluded':out,'survivors':survivors},open('quadratic_node_obstructions.json','w'),indent=2)
