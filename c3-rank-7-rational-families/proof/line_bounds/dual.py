import json,sys,subprocess
from pathlib import Path
import sympy as S
m=S.symbols('m')
for c in map(int,sys.argv[1:]):
 d=json.load(open('support_%s.json'%c));a,b,h=[S.Poly.from_list(d[k],m,domain=S.ZZ) for k in ['a','b','h']]
 assert a**3-27*b==h and a.content()==b.content()==h.content()==1 and a.gcd(b).degree()==0 and h.degree()==3*a.degree() and b.degree()<=h.degree()
 g=h.gcd(h.diff());expected={12:2*m-5,72:m-2}.get(c,1);assert g==S.Poly(expected,m,domain=S.ZZ);q=h.exquo(g**2);assert q.content()==1 and q.gcd(q.diff()).degree()==q.gcd(g).degree()==0
 f=Path('h%s_resid.txt'%c);f.write_text('\n'.join(map(str,q.all_coeffs()[::-1]))+'\n');out=subprocess.check_output(['./ddf',str(f),'11','13','17','19','23','29','31','37','41','43'],text=True);print(c,'DDF',out,flush=True)
 n=q.degree();poss=set(range(n+1));split=poss.copy()
 for line in out.splitlines():
  p,k,*ds=line.split();p=int(p)
  if k!='degrees':continue
  ds=list(map(int,ds));assert sum(ds)==n;v={0}
  for j in ds:v|={i+j for i in v}
  poss&=v
  if p%3==1:split&=v
 assert poss=={0,n} and n//2 not in split
 f0=S.Poly(m**3-3*m*m-4*m+13,m,domain=S.ZZ);assert f0.is_irreducible and b.rem(f0).is_zero and f0.eval(0)%13==0 and f0.diff().eval(0)%13!=0 and a.eval(0)%13!=0 and pow(3,3,13)==1 and pow(3,4,13)!=1
 print('DUAL ZERO',c,'repeated',g.as_expr(),'residual degree',n,'a(0) mod13',a.eval(0)%13,flush=True)
