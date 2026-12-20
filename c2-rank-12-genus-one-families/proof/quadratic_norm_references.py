"""Fixed-character norm allocation: include q^2 in original dual norm to recover polynomial M."""
import sympy as S,itertools,json
from pathlib import Path
s,t,z=S.symbols('s t z');here=Path(__file__).resolve().parent
src=here/'source-family.json'
if not src.exists():src=here/'source-family.json'
a=json.load(open(src,encoding='utf-8-sig'))['a_invariants'];A,B=map(S.sympify,(a[1],a[3]));C=S.factor(A*A-4*B)
cr=[S.Rational(v) for v in ('-31/115','-55/139','-55/219','-439/795')];anchor=S.Rational(-5,24)
def sqpoly(p):
 p=S.Poly(p,t)
 if p.is_zero:return None
 if p.degree()%2 or p.LC()<0 or not S.sqrt(p.LC()).is_Rational:return None
 n=p.degree()//2;g=S.sqrt(p.LC())*t**n
 for k in range(n-1,-1,-1):g+=S.Poly(p.as_expr()-g*g,t).nth(n+k)/(2*S.sqrt(p.LC()))*t**k
 return g if S.Poly(g*g,t)==p else None
rows=json.load(open('conic_twist_descent.json'));out=[];stats=[];seeds=[]
for row in rows[:2]:
 i=row['i'];q=S.sympify(row['q']);found=[]
 for mask in [9]:
  r,u=[cr[j] for j in range(4) if mask>>j&1];h=S.expand((t-r)*(t-u)/((anchor-r)*(anchor-u)));k=S.Poly(h,t).LC()
  D=z*z-k;T=r*z*z-k*u;W=S.expand(z*(T-r*D));m=6
  F=S.Poly(S.cancel((4*B*q*q).subs(t,T/D)*D**(2*m)),z);assert F.degree()==4*m
  lc=F.LC();assert S.sqrt(lc).is_Rational
  factors={f.monic():e for f,e in S.factor_list(F)[1]};choices=[];fixed=S.Poly(1,z)
  while factors:
   f,e=factors.popitem();g=S.Poly(f.as_expr().subs(z,-z),z).monic()
   if f==g:assert e%2==0;fixed*=f**(e//2)
   else:
    assert factors.pop(g)==e
    choices.append([f**j*g**(e-j) for j in range(e+1)])
  mat=S.Matrix([[S.Poly(S.expand(T**j*D**(m-j)),z).nth(2*k) for j in range(m+1)] for k in range(m+1)]).inv()
  matW=S.Matrix([[S.Poly(S.expand(W*T**j*D**(m-1-j)),z).nth(2*k+1) for j in range(m)] for k in range(m)]).inv()
  count=0;hits=[]
  for choices0 in itertools.product(*choices):
   P=fixed*S.prod(choices0)*S.sqrt(lc);Z=S.Poly(sum(x*t**j for j,x in enumerate(mat*S.Matrix([P.nth(2*k) for k in range(m+1)]))),t)
   for sg in (1,-1):
    num=S.Poly(sg*Z.as_expr()+A*q,t);M2,rem=num.div(S.Poly(h,t));count+=1
    if not rem.is_zero:continue
    nn0=sum(x*t**j for j,x in enumerate(matW*S.Matrix([P.nth(2*k+1) for k in range(m)])))
    if not any(x["Z"]==str(sg*Z.as_expr()) for x in seeds if x["i"]==i):seeds.append({"i":i,"q":str(q),"h":str(h),"Z":str(sg*Z.as_expr()),"n":str(nn0),"r":str(r),"u":str(u)})
    M=sqpoly(M2)
    if M is None:continue
    nn=sum(x*t**j for j,x in enumerate(matW*S.Matrix([P.nth(2*k+1) for k in range(m)])))
    assert S.cancel(nn**2-h*M**4+2*A*q*M*M-C*q*q/h)==0
    X=S.expand(h*M*M);Y=S.expand(h*M*nn);assert S.expand(Y*Y-X*(X*X-2*A*q*X+C*q*q))==0
    e={'i':i,'mask':mask,'q':str(q),'h':str(h),'M':str(M),'N':str(nn),'X':str(X),'Y':str(Y)}
    if not any(x['M']==e['M'] for x in hits):hits.append(e);print('HIT',i,mask,'M',M,flush=True)
  stats.append([i,mask,count,len(hits)]);found.extend(hits);print('tested',i,mask,count,'hits',len(hits),flush=True)
 out.extend(found)
 json.dump({'stats':stats,'hits':out},open('quadratic_norm_section_search.json','w'),indent=2)

json.dump(seeds,open('quadratic_norm_references.json','w'),indent=2)
print('pole seeds',len(seeds),flush=True)
