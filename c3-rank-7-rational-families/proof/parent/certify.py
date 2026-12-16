from fractions import Fraction as F
from math import gcd,isqrt,prod
from itertools import combinations
import sympy as S

def sq(v):
 v=F(v)
 if v<0:return None
 n,d=isqrt(v.numerator),isqrt(v.denominator)
 return F(n,d) if n*n==v.numerator and d*d==v.denominator else None

def add(P,Q,A,B,p=None):
 if P is None:return Q
 if Q is None:return P
 x,y=P;u,v=Q
 def red(w):return w if p is None else w%p
 def div(n,d):return n/d if p is None else n*pow(d%p,-1,p)%p
 if x==u:
  if red(y+v)==0:return None
  m=div(3*x*x+2*A*x+B,2*y)
 else:m=div(v-y,u-x)
 z=red(m*m-A-x-u);return z,red(m*(x-z)-y)
def mul(n,P,A,B,p=None):
 R=None
 while n:
  if n&1:R=add(R,P,A,B,p)
  P=add(P,P,A,B,p);n//=2
 return R
def red(v,p):v=F(v);return v.numerator*pow(v.denominator,-1,p)%p
def group(A,B,C,p):
 A,B,C=[red(v,p) for v in (A,B,C)]
 if (A*A*B*B-4*B**3-4*A**3*C-27*C*C+18*A*B*C)%p==0:raise ValueError('bad')
 sqs={}
 for y in range(p):sqs.setdefault(y*y%p,[]).append(y)
 G={None}|{(x,y) for x in range(p) for y in sqs.get((x*x*x+A*x*x+B*x+C)%p,[])}
 return A,B,G
def matrix(a,b,pts,ell,maxp=600):
 assert all(y*y+a*x*y+b*y==x**3 for x,y in pts)
 A=a*a/4;B=a*b/2;C=b*b/4;basis={};rec=[];g=0;counts=[]
 for p in S.primerange(5,maxp):
  if p==ell:continue
  try:aa,bb,G=group(A,B,C,p);pp=[(red(x,p),red(y+(a*x+b)/2,p)) for x,y in pts]
  except ValueError:continue
  g=gcd(g,len(G));counts.append((p,len(G)));assert all(P in G for P in pp)
  if len(G)%ell:continue
  H={mul(ell,P,aa,bb,p) for P in G};cos=[H];reps=[None];dims=0
  for P in sorted(G-{None}):
   if any(P in c for c in cos):continue
   old=list(zip(cos,reps));dims+=1
   for k in range(1,ell):
    Q=mul(k,P,aa,bb,p)
    for c,R in old:cos.append({add(T,Q,aa,bb,p) for T in c});reps.append(add(R,Q,aa,bb,p))
   if len(cos)*len(H)==len(G):break
  assert len(cos)==ell**dims and len(set.union(*cos))==len(G)
  for i,R in enumerate(reps):
   for j,Q in enumerate(reps):
    k=sum(((i//ell**d+j//ell**d)%ell)*ell**d for d in range(dims));assert add(R,Q,aa,bb,p) in cos[k]
  labs=[next(i for i,c in enumerate(cos) if P in c) for P in pp]
  for d in range(dims):
   row=[i//ell**d%ell for i in labs];v=row[:]
   for i in range(len(v)):
    if not v[i]:continue
    if i in basis:v=[(x-v[i]*y)%ell for x,y in zip(v,basis[i])]
    else:basis[i]=[x*pow(v[i],-1,ell)%ell for x in v];rec.append((p,row));break
  if g==3 and len(basis)==len(pts):break
 return len(basis),g,rec,counts
T=S.symbols('T');a=7*T*T+309;b=-91*(T*T-1)*(T*T-25)*(T*T-121)
# Five parent section polynomials, checked by the identities below.
P=[(-S.Rational(105,4)*T**4+S.Rational(1365,2)*T*T-S.Rational(2625,4),S.Rational(1323,8)*T**6-S.Rational(35721,8)*T**4+S.Rational(67473,8)*T*T-S.Rational(33075,8)),(S.Rational(91,4)*T**4-364*T**3+S.Rational(2457,2)*T*T+364*T-S.Rational(5005,4),S.Rational(637,8)*T**6-S.Rational(3185,2)*T**5+S.Rational(71981,8)*T**4-9555*T**3-S.Rational(247793,8)*T*T+S.Rational(22295,2)*T+S.Rational(175175,8)),(182*T**3-1274*T*T-8918*T+10010,91*T**6-1274*T**5-4459*T**4+72436*T**3+148421*T*T-490490*T+275275),(-21*T**4+126*T**3+1176*T*T-126*T-1155,189*T**6-16443*T**4-68040*T**3-35721*T*T+68040*T+51975),(-13*T**4+78*T**3+728*T*T-78*T-715,169*T**6-338*T**5-14365*T**4-31772*T**3+60671*T*T+32110*T-46475)]
for X,Y in P:assert S.expand(Y*Y+a*X*Y+b*Y-X**3)==0
Ds=[17181*T*T+26500,(17205*T*T-5083)/2,1871386-19065*T*T]
Xs=[-S.Rational(25,4)*(T*T-1)*(T*T-121),-S.Rational(1,4)*(T*T-25)*(T*T-121),-S.Rational(121,4)*(T*T-1)*(T*T-25)]
Vs=[]
for d,x in zip(Ds,Xs):
 c,fs=S.factor_list(S.cancel(((a*x+b)**2+4*x**3)/d),T);assert all(e%2==0 for f,e in fs) and sq(c) is not None
 v=sq(c)*prod(f**(e//2) for f,e in fs);assert S.expand(((a*x+b)**2+4*x**3)-v*v*d)==0;Vs.append(v);print('BISECTION',S.factor(x),S.factor(d),S.factor(v),flush=True)
def at(t,indices):
 aa,bb=[F(x.subs(T,t)) for x in [a,b]];assert bb and aa**3!=27*bb
 pts=[tuple(F(z.subs(T,t)) for z in p) for p in P]
 for i in indices:
  d=sq(F(Ds[i].subs(T,t)));assert d is not None;x=F(Xs[i].subs(T,t));v=F(Vs[i].subs(T,t));pts.append((x,(v*d-aa*x-bb)/2))
 return aa,bb,pts
if __name__=='__main__':
 aa,bb,pts=at(F(2417,727),[]);C=matrix(aa,bb,pts,5);print('PARENT',C[:3]);assert C[:2]==(5,3)
 u=S.symbols('u');rad=[u]+[d.subs(T*T,u) for d in Ds];js=[]
 for i,j,U0 in [(0,1,F(121)),(0,2,F(1)),(1,2,F(25))]:
  DD=[rad[0],rad[i+1],rad[j+1]];l=[F(S.Poly(d,u).LC()) for d in DD];k=prod(l);E=[-k*F(S.Poly(d,u).nth(0))/ll for d,ll in zip(DD,l)];A=-sum(E);B=sum(x*y for x,y in combinations(E,2));C=-prod(E);Q=(k*U0,k*prod(sq(F(d.subs(u,U0))) for d in DD));assert Q[1]**2==Q[0]**3+A*Q[0]**2+B*Q[0]+C
  g=0;cs=[]
  for p in S.primerange(5,100):
   try:n=len(group(A,B,C,p)[2])
   except ValueError:continue
   g=gcd(g,n);cs.append((p,n))
   if g==4:break
  assert mul(g,Q,A,B) is not None
  print('J',i,j,'ABC',A,B,C,'P',Q,'gcd',g,'counts',cs,flush=True)
  for n in [3,5]:
   q=mul(n,Q,A,B);u0=q[0]/k;t=sq(u0);assert t is not None and all(sq(F(d.subs(u,u0))) is not None for d in DD)
   aa,bb,pts=at(t,[i,j]);cert=matrix(aa,bb,pts,5,1000);print('PAIR',i,j,n,'T',t,'rank torsion rows',cert[:3],flush=True);assert cert[:2]==(7,3)
   js.append(aa**3*(aa**3-24*bb)**3/(bb**3*(aa**3-27*bb)))
 assert len(set(js))>1
