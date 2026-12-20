import json,sympy as S
from math import gcd,isqrt
from pathlib import Path
here=Path(__file__).resolve().parent;src=here/'source-family.json'
if not src.exists():src=here/'source-family.json'
t,s,w=S.symbols('t s w');a=json.load(open(src,encoding='utf-8-sig'))['a_invariants'];A,B=map(S.sympify,(a[1],a[3]));C=S.factor(A*A-4*B);d=-33994575*t*t+284943570*t+171517921

def square(x):
 u,v=S.fraction(S.cancel(x))
 for y in (u,v):
  c,fs=S.factor_list(y,t)
  if c<0 or not S.sqrt(c).is_Rational or any(e%2 for _,e in fs):return False
 return True

def count(a,b,c,p):return p+1+sum(0 if (z:=(x**3+a*x*x+b*x+c)%p)==0 else 1 if pow(z,(p-1)//2,p)==1 else -1 for x in range(p))
results=[]
for row in json.load(open('split_twist_witnesses.json')):
 q=S.sympify(row['q']);r=S.sqrt(q.subs(t,1));assert r.is_Integer and r>0
 assert S.Poly(d*q*B*C,t).gcd(S.Poly(d*q*B*C,t).diff()).degree()==0
 # Verify inherited rank-one point witness in twist character, on primal or dual.
 chosen=None
 for rec in row['entries']:
  R,n,h=map(S.sympify,(rec['R'],rec['n'],rec['h']));dual=S.cancel(n*n-h*R*R+2*A*R-C/h)==0
  aa,bb=(-2*A,C) if dual else (A,B)
  assert S.cancel(n*n-h*R*R-aa*R-bb/h)==0
  assert square(R/q)
  if square(h) or square(h*bb):continue
  u,v=S.fraction(S.cancel(R/q));lam=S.sqrt(S.factor(u))/S.sqrt(S.factor(v))
  # Equation proof avoids symbolic branch of sqrt: M²=qR, N=q*n, Y²=h² M² N².
  assert S.cancel(h*h*q*R*q*q*n*n-(h*q*R)*((h*q*R)**2+aa*q*h*q*R+bb*q*q))==0
  chosen={'h':rec['h'],'R':rec['R'],'n':rec['n'],'side':'dual' if dual else 'primal'};break
 assert chosen is not None
 F=S.Poly((d*q).subs(t,s+1),s);e=20554*r;assert F.nth(0)==e*e and F.gcd(F.diff()).degree()==0
 aa,bb,cc,dd=[F.nth(i) for i in (4,3,2,1)];A2=cc;A4=bb*dd-4*aa*e*e;A6=e*e*bb*bb+aa*dd*dd-4*aa*cc*e*e
 X=(2*e*(w+e)+dd*s)/s**2;Y=((X**2-4*e**2*aa)*s-(X*dd+2*e**2*bb))/(2*e)
 assert S.rem(S.together(Y*Y-X**3-A2*X**2-A4*X-A6).as_numer_denom()[0],w*w-F.as_expr(),w)==0
 x=S.Rational(dd*dd,4*e*e)-cc;y=-(x*dd+2*e*e*bb)/(2*e)
 assert y*y==x**3+A2*x*x+A4*x+A6
 disc=S.discriminant(t**3+A2*t*t+A4*t+A6,t);assert disc
 orders=[];g=0
 for p in S.primerange(5,300):
  if disc%p==0:continue
  n=count(int(A2),int(A4),int(A6),p);g=gcd(g,n);orders.append([int(p),n])
  if g<=2:break
 print(q,'base torsion bound',g,'P nonzero y',y!=0,flush=True)
 results.append({'q':str(q),'seed':[1,20554,int(r)],'point':chosen,'quartic':str(F.as_expr()),'Jacobian':[str(z) for z in (A2,A4,A6)],'P':[str(x),str(y)],'orders':orders,'positive_rank':bool(g<=2 and y!=0)})
json.dump(results,open('split_bases.json','w'),indent=2)
