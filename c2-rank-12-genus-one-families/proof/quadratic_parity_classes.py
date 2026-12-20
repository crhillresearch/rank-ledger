"""Completeness replay for q0/q1 norm-square parity classes on the rational h9 conic."""
import sympy as S,json,itertools
from collections import Counter
from pathlib import Path
here=Path(__file__).resolve().parent;t,z=S.symbols('t z');src=here/'source-family.json'
if not src.exists():src=here/'source-family.json'
A,B=map(S.sympify,(json.load(open(src,encoding='utf-8-sig'))['a_invariants'][i] for i in (1,3)));seeds=json.load(open('quadratic_norm_references.json'));out=[]
for i in (0,1):
 ss=[(j,r) for j,r in enumerate(seeds) if r['i']==i];q,h,r,u=map(S.sympify,(ss[0][1]['q'],ss[0][1]['h'],ss[0][1]['r'],ss[0][1]['u']));k=S.Poly(h,t).LC()
 D=S.Poly(z*z-k,z);T=S.Poly(r*z*z-k*u,z);W=S.Poly(z,z)*(T-r*D);m=6
 F=S.Poly(S.cancel((4*B*q*q).subs(t,T.as_expr()/D.as_expr())*D.as_expr()**(2*m)),z);assert F.degree()==24
 fct=[(f.monic(),e) for f,e in S.factor_list(F)[1]];by=dict(fct);pairs=[];fixed=[]
 while by:
  f,e=by.popitem();g=S.Poly(f.as_expr().subs(z,-z),z).monic()
  if g==f:assert e%2==0;fixed.append((f,e//2))
  else:assert by.pop(g)==e;pairs.append((f,g,e))
 top=-A.subs(t,r)*q.subs(t,r);bot=-A.subs(t,u)*q.subs(t,u)*D.eval(0)**6;assert top*top==F.LC() and bot*bot==F.eval(0)
 const=top*S.prod(f.eval(0)**e for f,e in fixed);expected=set();count=0
 for powers in itertools.product(*[range(e+1) for f,g,e in pairs]):
  if const*S.prod(f.eval(0)**j*g.eval(0)**(e-j) for (f,g,e),j in zip(pairs,powers))!=bot:continue
  count+=1;expected.add(tuple(j%2 for j in powers))
 def subst(P,deg):return sum((v*T**k*D**(deg-k) for (k,),v in P.terms()),S.Poly(0,z))
 actual=set()
 for seedid,row in ss:
  zz,nn=map(lambda x:S.Poly(row[x],t),('Z','n'));P=subst(zz,m)+W*subst(nn,m-1);assert P.degree()==12 and P.LC()==top and P.eval(0)==bot
  assert P*S.Poly(P.as_expr().subs(z,-z),z)==F
  for P0 in (P,S.Poly(P.as_expr().subs(z,-z),z)):
   aa=[]
   for f,g,e in pairs:
    v=0;PP=P0
    while PP.rem(f).is_zero:v+=1;PP=PP.exquo(f)
    aa.append(v%2)
   actual.add(tuple(aa))
 assert actual==expected,(len(actual),len(expected),actual^expected)
 out.append({'i':i,'factors':[(str(f.as_expr()),str(g.as_expr()),e) for f,g,e in pairs],'fixed':[(str(f.as_expr()),e) for f,e in fixed],'admissible_allocations':count,'expected_parity_classes':len(expected),'actual_parity_classes':len(actual),'seeds':len(ss)})
 print('candidate',i,'admissible allocations',count,'parity classes',len(expected),'seed count',len(ss),flush=True)
json.dump(out,open('quadratic_parity_classes.json','w'),indent=2)
