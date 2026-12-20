"""Independent replay of all rational-field arithmetic obstructions."""
import json, sympy as S, math
from fractions import Fraction as F
from pathlib import Path
here=Path(__file__).resolve().parent;t=S.Symbol('t');src=here/'source-family.json'
if not src.exists():src=here/'source-family.json'
A,B=map(S.sympify,(json.load(open(src,encoding='utf-8-sig'))['a_invariants'][i] for i in (1,3)));C=S.factor(A*A-4*B);d=-33994575*t*t+284943570*t+171517921
br=[F(x) for x in ('-5/24','-105/134','-37/67','23/3','-1/4','-63/353','-84/149','3/23')];cr=[F(x) for x in ('-31/115','-55/139','-55/219','-439/795')]
def co(ex):return tuple(F(int(c.p),int(c.q)) for c in S.Poly(ex,t).all_coeffs())
def ev(f,x):
 z=F(0)
 for c in f:z=z*x+c
 return z

def val(x,p):
 a,b=x.numerator,x.denominator;v=0
 while a%p==0:a//=p;v+=1
 while b%p==0:b//=p;v-=1
 return v,a*pow(b,-1,8 if p==2 else p)%(8 if p==2 else p)
def hs(a,b,p):
 if p=='real':return -1 if a<0 and b<0 else 1
 v,u=val(a,p);w,z=val(b,p)
 if p==2:return -1 if ((u-1)*(z-1)//4+v*(z*z-1)//8+w*(u*u-1)//8)%2 else 1
 return -1 if (v*w*((p-1)//2)+w*(pow(u,(p-1)//2,p)==p-1)+v*(pow(z,(p-1)//2,p)==p-1))%2 else 1

def sq(v):return v>=0 and math.isqrt(v.numerator)**2==v.numerator and math.isqrt(v.denominator)**2==v.denominator

# Recheck all 384 excluded node covers and their exact local conic obstruction.
seeds=json.load(open('quadratic_norm_references.json'));node=json.load(open('quadratic_node_obstructions.json'));assert sorted(r['seed'] for r in node['excluded'])==list(range(len(seeds))) and not node['survivors']
af,bf,bd=co(A),co(B),co(S.diff(B,t))
for rec in node['excluded']:
 r=seeds[rec['seed']];assert r['i']==rec['candidate'];x=F(rec['B_root']);assert x in br and ev(bf,x)==0 and ev(bd,x)!=0
 h,q,Z,n=map(S.sympify,(r['h'],r['q'],r['Z'],r['n']));hr,qr,zr,nr=[ev(co(v),x) for v in (h,q,Z,n)];ar=ev(af,x)
 assert hr and qr and zr and nr and ar and zr*zr==hr*nr*nr
 R=(zr+ar*qr)/hr;j=zr/nr;bb=4*nr-2*j*R;cc=hr*R;disc=bb*bb-4*R*cc
 assert [R,bb,cc,disc]==[F(rec[k]) for k in ('R','linear','constant','discriminant')]
 assert hs(R,disc,rec['place'])==-1
print('ALL 384 node Hilbert obstructions verified',flush=True)
# Confirm exact square / nonsquare classification at d and q roots for the product norm curve.
prod=json.load(open('product_norm_references.json'))['seeds'];H=S.sympify(prod[0]['h']);dp=S.Poly(d,t).monic();assert len(S.ground_roots(B,t))==8 and len(S.ground_roots(H,t))==4

def sqrtq(u,g):
 u=S.Poly(u,t).rem(g);b=g.nth(1);delta=b*b/4-g.nth(0);y=u.nth(1);x=u.nth(0)-y*b/2
 if y==0:
  for z,v in [(x,S.Integer(1)),(x/delta,t+b/2)]:
   if z>=0 and S.sqrt(z).is_Rational:return S.Poly(S.sqrt(z)*v,t)
  return None
 n=x*x-delta*y*y
 if n<0 or not S.sqrt(n).is_Rational:return None
 for sg in (1,-1):
  u2=(x+sg*S.sqrt(n))/2
  if u2>0 and S.sqrt(u2).is_Rational:
   U=S.sqrt(u2);rt=S.Poly(U+y/(2*U)*(t+b/2),t);assert (rt*rt-u).rem(g).is_zero;return rt
 return None
assert sqrtq(H,dp) is not None
refs=[]
for i in (0,1):
 r=next(r for r in prod if r['i']==i);h,q,Z,n,R=map(S.sympify,(r['h'],r['q'],r['Z'],r['N'],r['R']));assert h==H and sqrtq(h,S.Poly(q,t).monic()) is None
 assert S.cancel(Z*Z-h*n*n-4*B*d*d*q*q)==0 and S.cancel(h*R-Z-A*d*q)==0
 assert S.Poly(B*C*d*q,t).gcd(S.Poly(B*C*d*q,t).diff()).degree()==0
 for b in cr:assert Z.subs(t,S.Rational(b))==-A.subs(t,S.Rational(b))*d.subs(t,S.Rational(b))*q.subs(t,S.Rational(b))
 refs.append([co(h),co(R),co(2*n),co(Z-A*d*q),co(B*C*d*q)])
# Independently construct all branch-norm survivors, compact factored representation.
D0=ev(co(d),cr[0]);df=co(d);hp=co(-S.diff(H,t));branch=[]
for mask in range(512):
 for tors in range(4):
  exps=[0,-(mask&255).bit_count()%2,0,0] # parity only; exact valuation exponent below
  exps=[0,-((mask&255).bit_count()%2)-(tors&1)-((tors>>1)&1),tors&1,(tors>>1)&1]
  passed=True
  for j,x in enumerate(cr):
   v=F(1)
   for k,b in enumerate(br):
    if mask>>k&1:v*= (x-b)/(cr[0]-b)
   if mask>>8&1:v*=ev(df,x)/D0
   for k,r in enumerate(cr):
    if exps[k]:v*=((F(1) if x==r else x-r)/(cr[0]-r))**exps[k]
   v*=ev(hp,x)**exps[j]
   if not sq(v):passed=False;break
  if passed:branch.append((mask,tors))
assert branch==[(r['mask'],r['tors']) for r in json.load(open('product_divisor_classes.json'))['survivors']]
assert len(branch)==256 and all(tors==0 and (mask&255).bit_count()%2==0 for mask,tors in branch)
print('ALL 2048 product divisor classes branch-gated exactly, 256 survive',flush=True)

def normalize(f,p,k):
 vals=[]
 for z in f:
  if not z:vals.append(None);continue
  a,b=z.numerator,z.denominator;v=0
  while a%p==0:a//=p;v+=1
  while b%p==0:b//=p;v-=1
  vals.append(v)
 m0=min(x for x in vals if x is not None);scale=F(p)**(-2*(m0//2));mod=p**k
 return [(z*scale).numerator*pow((z*scale).denominator,-1,mod)%mod for z in f]
# Use actual k(x), rather than class representatives, to independently replay every local failure.
pr=json.load(open('product_local_obstructions.json'));assert not pr['survivors'] and {(r['i'],r['mask']) for r in pr['excluded']}=={(i,m) for i in (0,1) for m,_ in branch}
for r in pr['excluded']:
 i,m,x,p,k=r['i'],r['mask'],F(r['t']),r['p'],r['k'];hh,R,N,Z,db=[ev(z,x) for z in refs[i]];assert db
 kval=F(1)
 for j,b in enumerate(br):
  if m>>j&1:kval*=(x-b)/(cr[0]-b)
 if m>>8&1:kval*=ev(df,x)/D0
 assert kval
 mod=p**k;SQ={y*y%mod for y in range(mod)};a,b,c=normalize([kval,F(0),-kval*hh],p,k);d0,e,f=normalize([kval*R,kval*N,kval*Z],p,k)
 assert not any((a*u*u+b*u+c)%mod in SQ and (d0*u*u+e*u+f)%mod in SQ for u in range(mod))
 assert not any((c*u*u+b*u+a)%mod in SQ and (f*u*u+e*u+d0)%mod in SQ for u in range(0,mod,p))
print('ALL 512 product intersection local obstructions independently verified',flush=True)
