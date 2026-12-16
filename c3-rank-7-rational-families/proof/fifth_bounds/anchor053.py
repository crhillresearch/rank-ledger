import sympy as S
import json,sys
from fractions import Fraction as F
from math import gcd,isqrt
from pathlib import Path
import json
# Source parent/certify.py five fixed z3k3 sections at m=13/5.
def parent(t):
 return [(-F(105,4)*t**4+F(1365,2)*t*t-F(2625,4),F(1323,8)*t**6-F(35721,8)*t**4+F(67473,8)*t*t-F(33075,8)),(F(91,4)*t**4-364*t**3+F(2457,2)*t*t+364*t-F(5005,4),F(637,8)*t**6-F(3185,2)*t**5+F(71981,8)*t**4-9555*t**3-F(247793,8)*t*t+F(22295,2)*t+F(175175,8)),(182*t**3-1274*t*t-8918*t+10010,91*t**6-1274*t**5-4459*t**4+72436*t**3+148421*t*t-490490*t+275275),(-21*t**4+126*t**3+1176*t*t-126*t-1155,189*t**6-16443*t**4-68040*t**3-35721*t*t+68040*t+51975),(-13*t**4+78*t**3+728*t*t-78*t-715,169*t**6-338*t**5-14365*t**4-31772*t**3+60671*t*t+32110*t-46475)]
def red(x,p):return x.numerator*pow(x.denominator,-1,p)%p
def add(P,Q,a,b,p):
 if P is None:return Q
 if Q is None:return P
 x,y=P;u,v=Q
 if x==u and (y+v)%p==0:return None
 k=((3*x*x+2*a*x+b)*pow(2*y%p,-1,p) if x==u else (v-y)*pow((u-x)%p,-1,p))%p
 z=(k*k-a-x-u)%p;return z,(k*(x-z)-y)%p
def mul(n,P,a,b,p):
 Q=None
 while n:
  if n%2:Q=add(Q,P,a,b,p)
  P=add(P,P,a,b,p);n//=2
 return Q
def cert(a,b,pts):
 assert all(y*y+a*x*y+b*y==x**3 for x,y in pts)
 A=a*a/4;B=a*b/2;C=b*b/4;basis={};g=0;records=[];counts=[]
 for p in S.primerange(7,1500):
  try:aa,bb,cc=[red(z,p) for z in [A,B,C]];pp=[(red(x,p),red(y+(a*x+b)/2,p)) for x,y in pts]
  except ValueError:continue
  if (aa*aa*bb*bb-4*bb**3-4*aa**3*cc-27*cc*cc+18*aa*bb*cc)%p==0:continue
  sqs={}
  for y in range(p):sqs.setdefault(y*y%p,[]).append(y)
  G={None}|{(x,y) for x in range(p) for y in sqs.get((x**3+aa*x*x+bb*x+cc)%p,[])}
  assert all(P in G for P in pp);g=gcd(g,len(G));counts.append([p,len(G)])
  if len(G)%5:continue
  H={mul(5,P,aa,bb,p) for P in G};cos=[H];reps=[None];dims=0
  for P in sorted(G-{None}):
   if any(P in c for c in cos):continue
   old=list(zip(cos,reps));dims+=1
   for k in range(1,5):
    Q=mul(k,P,aa,bb,p)
    for c,R in old:cos.append({add(T,Q,aa,bb,p) for T in c});reps.append(add(R,Q,aa,bb,p))
   if len(cos)*len(H)==len(G):break
  assert len(cos)==5**dims and len(set.union(*cos))==len(G)
  for i,R in enumerate(reps):
   for j,Q in enumerate(reps):
    k=sum(((i//5**d+j//5**d)%5)*5**d for d in range(dims));assert add(R,Q,aa,bb,p) in cos[k]
  labs=[next(i for i,c in enumerate(cos) if P in c) for P in pp]
  for d in range(dims):
   row=[i//5**d%5 for i in labs];v=row[:]
   for i in range(len(v)):
    if not v[i]:continue
    if i in basis:v=[(x-v[i]*y)%5 for x,y in zip(v,basis[i])]
    else:basis[i]=[x*pow(v[i],-1,5)%5 for x in v];records.append([p,row]);break
  if g==3 and len(basis)==7:break
 print('ANCHOR CERT',len(basis),g,'rows',records,'counts',counts,flush=True);assert len(basis)==7 and g==3
 return records,counts
def run(key):
 i,j=map(int,key);mm=F(13,5);N,H=json.load(open(f'map_{key}.json'));ev=lambda p:sum(F(c)*mm**(len(p)-1-k) for k,c in enumerate(p));t=ev(N)/ev(H);a=7*t*t+309;b=-91*(t*t-1)*(t*t-25)*(t*t-121);assert b and a**3!=27*b;pts=parent(t)
 R=[F(1),F(25),F(121)];D=[((7+364/v)**2-v)*t*t-110*(7+364/v)+v*sum(w for w in R if w!=v) for v in R]
 for k in (i,j):
  x=-R[k]/4
  for l in range(3):
   if l!=k:x*=t*t-R[l]
  v=F(isqrt(D[k].numerator),isqrt(D[k].denominator));assert v*v==D[k];y=(x*t*v-a*x-b)/2;pts.append((x,y))
 print('T',key,t,flush=True);rows,counts=cert(a,b,pts);Path(f'anchor_{key}.json').write_text(json.dumps({'m':str(mm),'T':str(t),'rows':rows,'counts':counts}))
if __name__=='__main__':
 for key in sys.argv[1:]:run(key)
