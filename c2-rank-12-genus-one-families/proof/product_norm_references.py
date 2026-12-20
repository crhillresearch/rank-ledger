"""fixed-character interpolation including squared product character at d and q."""
import json,sympy as S,itertools
from pathlib import Path
here=Path(__file__).resolve().parent;t=S.Symbol('t');src=here/'source-family.json'
if not src.exists():src=here/'source-family.json'
a=json.load(open(src,encoding='utf-8-sig'))['a_invariants'];A,B=map(S.sympify,(a[1],a[3]));C=S.factor(A*A-4*B);d=-33994575*t*t+284943570*t+171517921
br=[S.Rational(x) for x in ('-5/24','-105/134','-37/67','23/3','-1/4','-63/353','-84/149','3/23')];cr=[S.Rational(x) for x in ('-31/115','-55/139','-55/219','-439/795')];h=S.expand(S.prod((t-r)/(br[0]-r) for r in cr));hp=S.Poly(h,t)
def sqrtq(u,g):
 u=S.Poly(u,t).rem(g);b=g.nth(1);delta=b*b/4-g.nth(0);y=u.nth(1);x=u.nth(0)-y*b/2
 if y==0:
  if x>=0 and S.sqrt(x).is_Rational:return S.Poly(S.sqrt(x),t)
  r=x/delta
  if r>=0 and S.sqrt(r).is_Rational:return S.Poly(S.sqrt(r)*(t+b/2),t)
  return None
 norm=x*x-delta*y*y
 if norm<0 or not S.sqrt(norm).is_Rational:return None
 for sg in (1,-1):
  u2=(x+sg*S.sqrt(norm))/2
  if u2<=0 or not S.sqrt(u2).is_Rational:continue
  U=S.sqrt(u2);V=y/(2*U);rt=S.Poly(U+V*(t+b/2),t);assert (rt*rt-u).rem(g).is_zero;return rt
 return None

def bound_rows(g,rt,zz,nn):
 v=[S.Poly(t**j,t).rem(g) for j in range(zz+1)];w=[(-rt*S.Poly(t**j,t)).rem(g) for j in range(nn+1)]
 return [[p.nth(k) for p in v+w] for k in range(g.degree())]
def balanced(g,zz,nn):
 v=[S.Poly(t**j,t).rem(g) for j in range(zz+1)];w=[S.Poly(t**j,t).rem(g) for j in range(nn+1)]
 return [[p.nth(k) for p in v]+[0]*(nn+1) for k in range(g.degree())]+[[0]*(zz+1)+[p.nth(k) for p in w] for k in range(g.degree())]
def rank(M,p):
 M=[r[:] for r in M];k=0
 for c in range(len(M[0])):
  u=next((i for i in range(k,len(M)) if M[i][c]),None)
  if u is None:continue
  M[k],M[u]=M[u],M[k];inv=pow(M[k][c],-1,p)
  for i in range(k+1,len(M)):
   if M[i][c]:
    x=M[i][c]*inv%p;M[i]=[(a-x*b)%p for a,b in zip(M[i],M[k])]
  k+=1
  if k==len(M):break
 return k
def red(v,p):v=S.Rational(v);return int(v.p)*pow(int(v.q),-1,p)%p
def sqpoly(p):
 p=S.Poly(p,t)
 if p.is_zero:return None
 if p.degree()%2 or p.LC()<0 or not S.sqrt(p.LC()).is_Rational:return None
 n=p.degree()//2;g=S.sqrt(p.LC())*t**n
 for k in range(n-1,-1,-1):g+=S.Poly(p.as_expr()-g*g,t).nth(n+k)/(2*S.sqrt(p.LC()))*t**k
 return g if S.Poly(g*g,t)==p else None
out=[];stats=[];seeds=[]
for rec in json.load(open('conic_twist_descent.json'))[':'] if False else json.load(open('conic_twist_descent.json'))[:4]:
 i=rec['i'];q=S.sympify(rec['q']);delta=d*q;ZZ=8;NN=6;cols=ZZ+NN+2
 groups=[]
 for r in br:
  v=S.sqrt(hp.eval(r));assert v.is_Rational
  g=S.Poly(t-r,t);groups.append([bound_rows(g,S.Poly(v,t),ZZ,NN),bound_rows(g,S.Poly(-v,t),ZZ,NN)])
 groups[0]=groups[0][:1]
 for f0 in (d,q):
  f=S.Poly(f0,t).monic();rt=sqrtq(h,f);gg=[balanced(f,ZZ,NN)]
  if rt is not None:
   lift=rt+f*((hp-rt*rt).exquo(f)*(2*rt).invert(f)).rem(f);assert (lift*lift-hp).rem(f*f).is_zero
   gg+=[bound_rows(f*f,lift,ZZ,NN),bound_rows(f*f,-lift,ZZ,NN)]
  groups.append(gg)
 print('char',i,'choices',[len(g) for g in groups],flush=True)
 mods=[]
 for p in (101,103,107,109,113,127,131,137,139,149,151,157,163,167,173):
  try:rr=[[[[red(v,p) for v in row] for row in opt] for opt in g] for g in groups]
  except ValueError:continue
  mods.append((p,rr))
  if len(mods)>=3:break
 count=passes=norms=hits=0
 for select in itertools.product(*[range(len(g)) for g in groups]):
  count+=1
  if any(rank([r for g,j in zip(rr,select) for r in g[j]],p)==cols for p,rr in mods):continue
  passes+=1;M=S.Matrix([r for g,j in zip(groups,select) for r in g[j]]);ker=M.nullspace()
  if len(ker)!=1:continue
  v=ker[0];Z=sum(v[j]*t**j for j in range(ZZ+1));n=sum(v[j+ZZ+1]*t**j for j in range(NN+1));f=S.cancel((Z*Z-h*n*n)/(4*B*delta*delta))
  if not f.is_Rational or f<=0 or not S.sqrt(f).is_Rational:continue
  norms+=1;Z/=S.sqrt(f);n/=S.sqrt(f)
  for sg in (1,-1):
   M2,rem=S.Poly(sg*Z+A*delta,t).div(hp)
   if not rem.is_zero:continue
   seeds.append({'i':i,'h':str(h),'q':str(q),'Z':str(sg*Z),'N':str(n),'R':str(M2.as_expr())})
   m=sqpoly(M2)
   if m is None:continue
   assert S.cancel(n*n-h*m**4+2*A*delta*m*m-C*delta*delta/h)==0
   X=S.expand(h*m*m);Y=S.expand(h*m*n);assert S.expand(Y*Y-X*(X*X-2*A*delta*X+C*delta*delta))==0
   hits+=1;entry={'i':i,'mask':15,'delta':str(delta),'h':str(h),'M':str(m),'N':str(n),'X':str(X),'Y':str(Y)};out.append(entry);print('PRODUCT SECTION',i,entry,flush=True)
 print('DONE',i,count,passes,norms,hits,flush=True);stats.append([i,count,passes,norms,hits]);json.dump({'stats':stats,'hits':out,'seeds':seeds},open('product_norm_references.json','w'),indent=2)
