from math import gcd
from sympy import primerange

def rankcert(coeff,pts,pmax=6000,ell=5):
 def fmod(x,p):return int(x.numerator)%p*pow(int(x.denominator)%p,-1,p)%p
 basis={};witness=[];g=0;orders=[];gcd_noell=False
 for p in primerange(7,pmax):
  try:A,B,C=[fmod(x,p) for x in coeff]
  except ValueError:continue
  if (A*A*B*B-4*B**3-4*A**3*C-27*C*C+18*A*B*C)%p==0:continue
  ch=[-1]*p;ch[0]=0
  for i in range(1,p):ch[i*i%p]=1
  N=p+1+sum(ch[(x*x*x+A*x*x+B*x+C)%p] for x in range(p))
  if g!=1:orders.append([p,N]);g=gcd(g,N)
  if N%ell:gcd_noell=True;continue
  if (N//ell)%ell==0:continue
  def plus(U,V):
   if U is None:return V
   if V is None:return U
   x,y=U;a,b=V
   if x==a:
    if (y+b)%p==0:return None
    s=(3*x*x+2*A*x+B)*pow(2*y%p,-1,p)%p
   else:s=(b-y)*pow((a-x)%p,-1,p)%p
   z=(s*s-A-x-a)%p;return z,(s*(x-z)-y)%p
  def mm(U,n):
   R=None
   while n:
    if n&1:R=plus(R,U)
    n//=2
    if n:U=plus(U,U)
   return R
  V=[]
  for x,y in pts:
   try:U=(fmod(x,p),fmod(y,p))
   except ValueError:U=None
   V.append(mm(U,N//ell))
  Q=next((U for U in V if U is not None),None)
  if Q is None:continue
  group=[mm(Q,i) for i in range(ell)]
  if any(P not in group for P in V):continue
  row=[group.index(P) for P in V]
  rr=row[:]
  for i in sorted(basis):
   if rr[i]:
    k=rr[i];rr=[(a-k*b)%ell for a,b in zip(rr,basis[i])]
  if any(rr):
   i=next(i for i,v in enumerate(rr) if v);fac=pow(rr[i],-1,ell);basis[i]=[(x*fac)%ell for x in rr];witness.append([p,N,row])
   if len(basis)==len(pts) and gcd_noell and g==1:break
 return {'rank':len(basis),'torsion_gcd':g,'torsion_orders':orders,'mod':ell,'rows':witness,'ell_torsion_excluded':gcd_noell}
