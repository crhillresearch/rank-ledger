import json,sympy as S
from math import gcd
s,u,w=S.symbols('s u w');j=json.load(open('conic_twist_descent.json'));seeds=json.load(open('conic_base_seeds.json'))['seeds'];out=[]
def count(a,b,c,p):return p+1+sum(0 if (z:=(x**3+a*x*x+b*x+c)%p)==0 else 1 if pow(z,(p-1)//2,p)==1 else -1 for x in range(p))
for k,ss in seeds.items():
 r,ev=map(S.Rational,ss[0]);F=S.Poly(S.sympify(j[int(k)]['D']).subs(s,u+r),u);assert F.nth(0)==ev*ev;assert F.gcd(F.diff()).degree()==0
 a,b,c,d=[F.nth(i) for i in (4,3,2,1)];e=ev;A2=c;A4=b*d-4*a*e*e;A6=e*e*b*b+a*d*d-4*a*c*e*e;disc=S.discriminant(s**3+A2*s*s+A4*s+A6,s);assert disc
 X=(2*e*(w+e)+d*u)/u**2;Y=((X**2-4*e**2*a)*u-(X*d+2*e**2*b))/(2*e);assert S.rem(S.together(Y*Y-X**3-A2*X**2-A4*X-A6).as_numer_denom()[0],w*w-F.as_expr(),w)==0
 x=S.Rational(d*d,4*e*e)-c;y=-(x*d+2*e*e*b)/(2*e);assert y*y==x**3+A2*x*x+A4*x+A6
 orders=[];g=0
 for p in S.primerange(5,500):
  if disc%p==0:continue
  n=count(int(A2)%int(p),int(A4)%int(p),int(A6)%int(p),p);g=gcd(g,n);orders.append([int(p),n]);
  if g<=2:break
 print('candidate',k,'positive base rank',g<=2 and y!=0,'orders',orders,flush=True)
 # Compute a nonsingular rational fiber via double of P and inverse quartic map.
 def add(P,Q):
  if P is None:return Q
  if Q is None:return P
  x,y=P;z,w=Q
  if x==z and y==-w:return None
  m=(3*x*x+2*A2*x+A4)/(2*y) if x==z else (w-y)/(z-x);v=m*m-A2-x-z;return (v,m*(x-v)-y)
 data=json.load(open('conic_model.json'));AA,BB=map(S.sympify,(data['A'],data['B']));P=(x,y);Q=P;good=[]
 for n in range(1,6):
  if Q is None:break
  xx,yy=Q
  if xx*xx-4*e*e*a!=0:
   uu=S.cancel((2*e*yy+xx*d+2*e*e*b)/(xx*xx-4*e*e*a));ww=S.cancel((xx*uu*uu-d*uu)/(2*e)-e);assert ww*ww==F.eval(uu)
   sv=uu+r;av,bv=[S.Rational(z.subs(s,sv)) for z in (AA,BB)]
   if bv*(av*av-4*bv):
    gg=0;fib=[]
    for p in S.primerange(5,500):
     try:aa0=int(av.p)*pow(int(av.q),-1,int(p))%p;bb0=int(bv.p)*pow(int(bv.q),-1,int(p))%p
     except ValueError:continue
     if bb0*(aa0*aa0-4*bb0)%p==0:continue
     nn=count(aa0,bb0,0,p);gg=gcd(gg,nn);fib.append([int(p),nn]);
     if gg==2:break
    if gg==2:good=[str(sv),str(ww),n,fib];break
  Q=add(Q,P)
 print('good split fiber',k, bool(good), 'multiple',good[2] if good else None,flush=True)
 out.append({'i':int(k),'s0':str(r),'e':str(e),'F':str(F.as_expr()),'jacobian':[str(z) for z in (A2,A4,A6)],'P':[str(x),str(y)],'orders':orders,'positive_rank':bool(g<=2 and y!=0),'smooth_C2_seed':good})
json.dump(out,open('conic_bases.json','w'),indent=2)
