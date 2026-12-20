"""local tests of all surviving product-divisor intersection-of-quadrics covers."""
import json,sympy as S,math
from fractions import Fraction as F
from pathlib import Path
from collections import Counter
here=Path(__file__).resolve().parent;t=S.Symbol('t');src=here/'source-family.json'
if not src.exists():src=here/'source-family.json'
A,B=map(S.sympify,(json.load(open(src,encoding='utf-8-sig'))['a_invariants'][i] for i in (1,3)));C=S.factor(A*A-4*B);d=-33994575*t*t+284943570*t+171517921
br=[F(x) for x in ('-5/24','-105/134','-37/67','23/3','-1/4','-63/353','-84/149','3/23')];cr=[F(x) for x in ('-31/115','-55/139','-55/219','-439/795')]

def co(ex):return tuple(F(int(c.p),int(c.q)) for c in S.Poly(ex,t).all_coeffs())
def ev(f,x):
 z=F(0)
 for y in f:z=z*x+y
 return z

def vp(n,p):
 v=0
 while n%p==0:n//=p;v+=1
 return v,n

def kclass(x,p):
 v,u=vp(x.numerator,p);w,z=vp(x.denominator,p);par=(v-w)%2
 if p==2:return par*4+((u*pow(z,-1,8)%8)-1)//2
 val=u*pow(z,-1,p)%p;return 2*par+int(pow(val,(p-1)//2,p)==p-1)

def normalized(v,p,m):
 minv=min(vp(x.numerator,p)[0]-vp(x.denominator,p)[0] for x in v if x)
 scale=F(p)**(-2*(minv//2));v=[x*scale for x in v]
 return [x.numerator*pow(x.denominator,-1,m)%m for x in v]
ps=[(2,9),(3,5),(5,3),(7,3),(11,2),(13,2),(17,2),(19,2),(23,2),(29,2),(31,2),(37,1),(41,1),(43,1),(47,1),(53,1),(59,1),(61,1),(67,1),(71,1),(73,1),(79,1),(83,1),(89,1),(97,1),(101,1),(103,1),(107,1),(109,1),(113,1),(127,1),(131,1),(137,1),(139,1),(149,1),(151,1),(157,1),(163,1),(167,1),(173,1),(179,1),(181,1),(191,1),(193,1),(197,1),(199,1)]
local={}
for p,k in ps:
 m=p**k;sq={x*x%m for x in range(m)};tab=[(x*x%m,x) for x in range(m)];tab1=[(x*x%m,x) for x in range(0,m,p)]
 if p==2:reps=[1,3,5,7,2,6,10,14]
 else:u=next(x for x in range(2,p) if pow(x,(p-1)//2,p)==p-1);reps=[1,u,p,p*u]
 local[p]=(m,sq,tab,tab1,reps)

def allowed(f1,f2,p,classes):
 m,sq,tab,tab1,reps=local[p];ok=[]
 for j in classes:
  k=reps[j];a,b,c=normalized([k*x for x in f1],p,m);d,e,f=normalized([k*x for x in f2],p,m)
  if any((a*x2+b*x+c)%m in sq and (d*x2+e*x+f)%m in sq for x2,x in tab) or any((c*x2+b*x+a)%m in sq and (f*x2+e*x+d)%m in sq for x2,x in tab1):ok.append(j)
 return set(ok)
rows=json.load(open('product_divisor_classes.json'))['survivors'];assert len(rows)==256 and all(r['tors']==0 and (r['mask']&255).bit_count()%2==0 for r in rows)
ddf=co(d);dd0=ev(ddf,cr[0]);seed0=[]
for i in (0,1):
 r=next(r for r in json.load(open('product_norm_references.json'))['seeds'] if r['i']==i);h,q,Z,n,R=map(S.sympify,(r['h'],r['q'],r['Z'],r['N'],r['R']));assert S.cancel(Z*Z-h*n*n-4*B*d*d*q*q)==0 and S.cancel(h*R-Z-A*d*q)==0
 seed0.append([co(h),co(R),co(2*n),co(Z-A*d*q),co(B*C*d*q)])
params=sorted({F(m,n) for n in range(1,13) for m in range(-40,41) if math.gcd(m,n)==1},key=lambda x:(max(abs(x.numerator),x.denominator),abs(x),x))
active=[(i,r['mask']) for i in (0,1) for r in rows];excluded=[]
for j,x in enumerate(params):
 if any(ev(r[-1],x)==0 for r in seed0):continue
 base=[(x-r)/(cr[0]-r) for r in br]+[ev(ddf,x)/dd0];kv={}
 for _,mask in active:
  if mask in kv:continue
  v=F(1)
  for k,b in enumerate(base):
   if mask>>k&1:v*=b
  kv[mask]=v
 for i,fs in enumerate(seed0):
  h,R,N,Z=[ev(z,x) for z in fs[:-1]];f1=[F(1),F(0),-h];f2=[R,N,Z];aa=[mask for i0,mask in active if i0==i]
  for p,k in ps:
   if not aa:break
   classes={m:kclass(kv[m],p) for m in aa};allow=allowed(f1,f2,p,set(classes.values()));keep=[]
   for m in aa:
    if classes[m] in allow:keep.append(m)
    else:excluded.append({'i':i,'mask':m,'t':str(x),'p':p,'k':k,'class':classes[m],'allowed':sorted(allow)})
   aa=keep
  active=[r for r in active if r[0]!=i]+[(i,m) for m in aa]
 if j<10 or j%25==0:print('at',x,'tested',j+1,'remain',Counter(i for i,m in active),flush=True)
 if not active:break
 if j%25==0:json.dump({'excluded':excluded,'survivors':active,'tested':j+1},open('product_local_obstructions_partial.json','w'),indent=2)
print('RESULT',len(excluded),'survive',active,flush=True);json.dump({'excluded':excluded,'survivors':active,'tested':j+1},open('product_local_obstructions.json','w'),indent=2)
