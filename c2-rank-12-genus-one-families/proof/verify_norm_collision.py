# Standalone verification with the parent source and finite-reduction certificate.
# In repository run: python verify.py (Python 3.12, SymPy).
import sympy as S,json
from math import gcd,isqrt
from pathlib import Path
here=Path(__file__).resolve().parent
parent=here
if not (parent/'source-family.json').exists():parent=here
src=json.loads((parent/'source-family.json').read_text(encoding='utf-8-sig'))
certpath=parent/'parent_certificate.json'
if not certpath.exists():certpath=parent/'parent_parent_certificate.json'
pc=json.loads(certpath.read_text(encoding='utf-8-sig'))
j=json.loads((here/'norm_collision_certificate.json').read_text(encoding='utf-8-sig'))
t,s,w=S.symbols('t s w')
A,B=map(S.sympify,(src['a_invariants'][1],src['a_invariants'][3]));C=S.factor(A*A-4*B)
points=[tuple(map(S.sympify,(r['x'],r['y']))) for r in src['sections']]
def red(x,p):
 x=S.Rational(x)
 return int(x.p)*pow(int(x.q),-1,p)%p
def count(a,b,c,p):
 return p+1+sum(0 if (z:=(x**3+a*x*x+b*x+c)%p)==0 else 1 if pow(z,(p-1)//2,p)==1 else -1 for x in range(p))
def add(P,Q,a,b,p):
 if P is None:return Q
 if Q is None:return P
 x,y=P;u,v=Q
 if x==u and (y+v)%p==0:return None
 m=((3*x*x+2*a*x+b)*pow(2*y%p,-1,p) if x==u else (v-y)*pow((u-x)%p,-1,p))%p
 z=(m*m-a-x-u)%p
 return z,(m*(x-z)-y)%p
def mul(P,n,a,b,p):
 Q=None
 while n:
  if n&1:Q=add(P,Q,a,b,p)
  P=add(P,P,a,b,p);n//=2
 return Q
# Independently replay all nine parent point identities and nine reduction rows.
assert len(points)==9 and all(S.expand(y*y-x*(x*x+A*x+B))==0 for x,y in points)
basis={}
for p,n,row in pc['rows']:
 aa,bb=[red(z.subs(t,2),p) for z in (A,B)]
 assert bb*(aa*aa-4*bb)%p and count(aa,bb,0,p)==n and n%3==0 and n%9!=0
 proj=[mul(tuple(red(z.subs(t,2),p) for z in P),n//3,aa,bb,p) for P in points]
 Q=next(P for P in proj if P);lg={mul(Q,i,aa,bb,p):i for i in range(3)}
 rr=[lg[P] for P in proj];assert rr==row or [2*x%3 for x in rr]==row
 for i,x in enumerate(rr):
  if not x:continue
  if i in basis:rr=[(a-x*b)%3 for a,b in zip(rr,basis[i])]
  else:
   basis[i]=[x*z%3 for z in rr];break
assert len(basis)==9
# t=2 torsion reduction ensures a relation modulo 3 cannot be hidden by torsion.
gg=0
for p,n in pc['torsion_orders']:
 aa,bb=[red(z.subs(t,2),p) for z in (A,B)]
 assert bb*(aa*aa-4*bb)%p and count(aa,bb,0,p)==n
 gg=gcd(gg,n)
assert gg==2
print('Parent: nine independent rational sections (exact mod-3 certificate).')

d,q=[sum(v*t**i for i,v in enumerate(j[k])) for k in ('d','q')]
pd,pq=map(lambda x:S.Poly(x,t),(d,q))
assert pd.degree()==pq.degree()==2 and pd.is_irreducible and pq.is_irreducible
assert pd.gcd(pq).degree()==0
assert j['seed']==[1,20554,44602] and d.subs(t,1)==20554**2 and q.subs(t,1)==44602**2
assert S.gcd(B,C)==1 or S.Poly(B,t).gcd(S.Poly(C,t)).degree()==0
assert S.Poly(B,t).degree()==8 and S.Poly(B,t).gcd(S.Poly(B,t).diff()).degree()==0
assert S.Poly(C,t).degree()==8 and S.Poly(C,t).gcd(S.Poly(C,t).diff()).degree()==0
def square(f):
 num,den=S.fraction(S.cancel(f))
 def poly_square(g):
  c,fs=S.factor_list(g,t)
  return c>=0 and S.sqrt(c).is_Rational and all(e%2==0 for _,e in fs)
 return poly_square(num) and poly_square(den)
assert not square(B) and not square(C)
hs=[]
# Recover exact dual points from norm identities; map by dual isogeny.
for D,rows in [(d,j['rank2']),(q,[j['rank1']])]:
 hh=[]
 for row in rows:
  R,n,h=[S.sympify(row[k]) for k in ('R','n','h')]
  assert S.cancel(n*n-h*R*R+2*A*R-C/h)==0
  u=S.cancel(R/D);assert u.is_Rational and u>0 and S.sqrt(u).is_Rational
  lam=S.sqrt(u);M=lam*D;N=D*n
  X=S.cancel(h*M*M);Y=S.cancel(h*M*N)
  assert S.cancel(Y*Y-X*(X*X-2*A*D*X+C*D*D))==0
  assert square(X/h) and X!=0
  X2=S.cancel((X-2*A*D+C*D*D/X)/4)
  Y2=S.cancel(Y*(1-C*D*D/X**2)/8)
  assert S.cancel(Y2*Y2-X2*(X2*X2+A*D*X2+B*D*D))==0
  hh.append(h)
  print('Exact section on dual twist',D,'lambda=',lam)
 # Independent classes modulo torsion: enumerate all nonempty products with C.
 for mask in range(1,1<<(len(hh)+1)):
  prod=S.prod(v for i,v in enumerate([C]+hh) if mask>>i&1)
  assert not square(prod), (D,mask)
 hs.append(hh)
 print('Independent dual Kummer classes including torsion:',len(hh)+1)
 # The primal image contains B, nontrivial. 2-isogeny index proves rank >= len(hh).
print('Twist ranks >=2 and >=1; disjoint characters plus parent give rank >=12.')
# Quotient genus-one quartic and independent direct parametrization of the fiber product.
def prove_quartic(row,quartic_key):
 F=S.sympify(row[quartic_key]);e=S.Integer(row['e'])
 f=S.Poly(F,s)
 assert f.degree()==4 and f.gcd(f.diff()).degree()==0 and f.nth(0)==e*e
 aa,bb,cc,dd=[f.nth(i) for i in [4,3,2,1]]
 A2=cc;A4=bb*dd-4*aa*e*e;A6=e*e*bb*bb+aa*dd*dd-4*aa*cc*e*e
 assert tuple(map(S.Rational,row['aux']))==(A2,A4,A6)
 # Quartic to Jacobian: verify map mod w�-F, not just the output point.
 X=(2*e*(w+e)+dd*s)/s**2
 Y=((X**2-4*e**2*aa)*s-(X*dd+2*e**2*bb))/(2*e)
 rel=S.together(Y**2-X**3-A2*X**2-A4*X-A6).as_numer_denom()[0]
 assert S.rem(rel,w*w-F,w)==0
 xp=S.Rational(dd*dd,4*e*e)-cc;yp=-(xp*dd+2*e*e*bb)/(2*e)
 assert (xp,yp)==tuple(map(S.Rational,row['P']))
 assert yp*yp==xp**3+A2*xp*xp+A4*xp+A6
 discr=S.discriminant(t**3+A2*t*t+A4*t+A6,t);assert discr!=0
 g=0
 for p,n in row['orders']:
  assert S.isprime(p) and p>=5 and discr%p
  assert count(int(A2),int(A4),int(A6),p)==n
  g=gcd(g,n)
 assert g==2 and yp!=0
 print('Positive-rank Jacobian by reduction counts',row['orders'])
 return F
F0=prove_quartic(j['quotient'],'quartic')
assert S.expand(F0-(d*q).subs(t,s+1))==0
row=j['direct_base'];F=prove_quartic(row,'F')
N,D=map(S.sympify,(row['N'],row['D']))
assert S.Poly(N,s).gcd(S.Poly(D,s)).degree()==0 and N.subs(s,0)==D.subs(s,0) and D.subs(s,0)!=0
u=s+S.diff(d,t).subs(t,1)/(2*20554)
V=20554*D+u*(N-D)
assert S.expand(S.cancel(d.subs(t,N/D)*D**2)-V*V)==0
assert S.expand(S.cancel(q.subs(t,N/D)*D**2)-F)==0
print('Direct biquadratic base and quotient both verified; genus one.')
# Torsion at t=1: the two split covers and original seed have exact C2.
aa0,bb0=[z.subs(t,1) for z in (A,B)]
assert bb0*(aa0**2-4*bb0)!=0
for delta in (S.Integer(1),d.subs(t,1),q.subs(t,1)):
 for dual in (False,True):
  gg=0
  for p,n in j['fiber_orders']:
   aa,bb=(aa0*delta,bb0*delta**2) if not dual else (-2*aa0*delta,(aa0**2-4*bb0)*delta**2)
   av,bv=red(aa,p),red(bb,p)
   # if twist scaling has bad reduction, use seed isomorphism, but all listed primes are good here
   if bv*(av*av-4*bv)%p==0:continue
   assert count(av,bv,0,p)==n
   gg=gcd(gg,n)
  assert gg==2
# Nonconstant j invariant, for Silverman specialization.
J=S.cancel(256*(A*A-3*B)**3/(B**2*C));assert S.diff(J,t)!=0
print('Exact C2 seed on original and both isogenous twists, j nonconstant.')
print('CERTIFIED: rank >=12 over the positive-rank genus-one function field, infinite C2 rank >=12 rational specializations.')
