"""split the seven surviving rank11 twists into q and d*q on the original EK parent."""
import json,sympy as S
from pathlib import Path
s,t=S.symbols('s t');here=Path(__file__).resolve().parent
src=(here/'support_descent.py').read_text(encoding='utf-8-sig');src=src[:src.index('assert modpoly(H,97).is_irreducible')];src=src.replace('def screen_group(p, roots, dual, alive):','def screen_group(p, roots, dual, alive, scale):').replace('    scale=int(d.eval(t0))%p','    scale=int(scale)%p')
ns={'__file__':str(here/'support_descent.py')};exec(compile(src,'support_core','exec'),ns);mp=ns['modpoly'];screen=ns['screen_group'];A,B,C=ns['A'],ns['B'],ns['C'];d=ns['q1'];assert ns['modpoly'](ns['H'],97).is_irreducible
N=s*s-41108*s+250948995;D=s*s+33994575
matrix=S.Matrix([[S.Poly(v,s).nth(i) for v in [N*N,N*D,D*D]] for i in range(5)])
results=[]
for i,row in enumerate(json.load(open('conic_twist_screen.json'))['survivors']):
 Q=S.Poly(row['D'],s);sol=list(S.linsolve((matrix,S.Matrix([Q.nth(k) for k in range(5)]))));assert len(sol)==1
 q=S.Poly(sum(x*t**(2-j) for j,x in enumerate(sol[0])),t).as_expr();assert S.cancel(q.subs(t,N/D)*D**2-Q.as_expr())==0
 assert S.Poly(B*C*d*q,t).gcd(S.Poly(B*C*d*q,t).diff()).degree()==0
 assert S.Poly(q,t).is_irreducible
 # Use true leading coefficient even when q(1) isn't square; no normalization of twist to a false square seed.
 cases={'q':1,'product':2};al={k:[list(range(1<<(8+n))),list(range(1<<(5+n)))] for k,n in cases.items()};records=[]
 for p0 in S.primerange(7,6000):
  p=int(p0)
  try:a,b,c,g,h=map(lambda x:mp(x,p),(A,B,C,d,q))
  except ValueError:continue
  if [z.degree() for z in (a,b,c,g,h)]!=[4,8,8,2,2]:continue
  f=b*c*g*h
  if f.gcd(f.diff()).degree():continue
  rr=[sorted(int(x)%p for x in S.ground_roots(f)) for f in (g,h)]
  if not all(len(r)==2 for r in rr):continue
  for k,rs,scale in [('q',[rr[1]],h.LC()),('product',rr,g.LC()*h.LC())]:
   for dual in (0,1):al[k][dual],_=screen(p,rs,dual,al[k][dual],scale)
  records.append(p)
  if len(records)>=55:break
 upper={k:sum(len(x).bit_length()-1 for x in v)-2 for k,v in al.items()}
 print(i,q,'upper',upper,'masks',al,flush=True)
 results.append({'i':i,'q':str(q),'D':row['D'],'upper':upper,'masks':al,'primes':records,'entries':row['entries']})
json.dump(results,open('conic_twist_descent.json','w'),indent=2)
