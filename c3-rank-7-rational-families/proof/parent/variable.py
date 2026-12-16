# Main completed variable graph only; other graph choices timed out.
from certify import matrix,mul,group,sq,F,prod,gcd
from itertools import combinations
import sympy as S
m,T,u=S.symbols('m T u');K=S.QQ.frac_field(m);M=K.gens[0]
e=M*M-3*M+1;d=3*M*M-15*M+19;q=(5*M*M-25*M+31)/e;r=(M*M-7*M+11)/e
l=-e/d;alpha=1/l
w=(M**6-15*M**5+154*M**4-915*M**3+2842*M*M-4335*M+2577)/(e*e*d)
B0=-(M**3-12*M*M+41*M-43)*(M**3-3*M*M-4*M+13)/d**3
beta=w/l;B=B0/l**3
assert beta==4*B-q*r
assert q*q-3*q*r-3*q+r*r+3*r+1==0
R=[-r,-q,-K.one,K.one,q,r];A=S.Poly.from_list([alpha,K.zero,beta],T,domain=K);b=S.Poly(1,T,domain=K).mul_ground(-B)
for R0 in R:b*=S.Poly.from_list([K.one,-R0],T,domain=K)
L=[M**3-3*M*M-4*M+13,M**3-12*M*M+41*M-43]
W0=[([(0,2),(1,3),(4,5)],[L[0]/((M-3)*d),L[1]/((M-3)*d),(M-3)**2/d]), ([(0,4),(1,2),(3,5)],[L[0]/((M-2)*d),(M-2)**2/d,L[1]/((M-2)*d)]), ([(0,4),(1,3),(2,5)],[-L[1]/((2*M-5)*d),-L[0]/((2*M-5)*d),(2*M-5)**2/d])]
W=[]
for inds,ww in W0:
 for flip in [False,True]:
  inds1=[(5-i,5-j) for i,j in inds] if flip else inds
  f,g,h=[S.Poly.from_list([K.one,-R[i]],T,domain=K)*S.Poly.from_list([K.one,-R[j]],T,domain=K) for i,j in inds1];f,g,h=[x.mul_ground(v/l) for x,v in zip([f,g,h],ww)]
  assert f+g+h==A and f*g*h==b;W.append((f,g,h))
c=S.symbols('c');Wq=(K.to_sympy(w)+K.to_sympy(r*r)+(1-K.to_sympy(r*r))*c)/K.to_sympy(r*r-q*q);Wr=1-c-Wq
roots=S.ground_roots(S.Poly(c*Wq*Wr+K.to_sympy(B0),c,domain=K),c)
assert len(roots)==3
for x in roots:
 v=[K.from_sympy(S.cancel(h.subs(c,x)))/l for h in [c,Wq,Wr]]
 f,g,h=[S.Poly.from_list([K.one,K.zero,-rr*rr],T,domain=K).mul_ground(k) for rr,k in zip([K.one,q,r],v)]
 assert f+g+h==A and f*g*h==b;W.append((f,g,h))
print('nine matching identities PASS',flush=True)
RR=[K.one,q*q,r*r];D=[]
for i,R0 in enumerate(RR):
 j,k=[j for j in range(3) if j!=i];C=alpha+4*B/R0
 LL=C*C-R0;CC=-2*q*r*C+R0*(RR[j]+RR[k]);D.append((LL,CC))
 x=S.Poly.from_list([K.one,K.zero,-RR[j]],T,domain=K)*S.Poly.from_list([K.one,K.zero,-RR[k]],T,domain=K);x=x.mul_ground(-R0/4)
 G=(A*x+b)**2+4*x**3
 assert G==x*x*S.Poly.from_list([LL,K.zero,CC,K.zero,K.zero],T,domain=K)
print('three variable bisections PASS',flush=True)
def val(k,m0):return F(K.to_sympy(k).subs(m,m0))
def at(m0,t,indices):
 aa=val(alpha,m0)*t*t+val(beta,m0);rr=[val(x,m0) for x in RR];bb=-val(B,m0)*prod(t*t-x for x in rr);assert bb and aa**3!=27*bb
 def ev(p):return sum(val(p.rep.nth(j),m0)*t**j for j in range(p.degree()+1))
 pts=[]
 for f,g,h in W:
  f,g=ev(f),ev(g);pts.append((-f*g,f*f*g))
 for i in indices:
  x=-rr[i]/4*prod(t*t-rr[j] for j in range(3) if i!=j);v=sq(val(D[i][0],m0)*t*t+val(D[i][1],m0));assert v is not None;pts.append((x,(x*t*v-aa*x-bb)/2))
 return aa,bb,pts
m0=F(13,5);assert [val(x,m0) for x in [q,r,alpha,beta,B]]==[5,11,7,309,91]
aa,bb,pts=at(m0,F(2417,727),[]);C=matrix(aa,bb,pts,5,500);print('PARENT MATCHINGS',C[:3],flush=True);assert C[:2]==(5,3)
i,j,k0=0,1,2
DD=[(K.one,K.zero),D[i],D[j]];kk=prod(L for L,C in DD);E=[-kk*C/L for L,C in DD];JA=-sum(E);JB=sum(x*y for x,y in combinations(E,2));JC=-prod(E);U0=RR[k0];t0=[K.one,q,r][k0]
lifts=[t0]+[(alpha*U0+beta+4*B/RR[ii]*(U0-RR[ii]))/t0 for ii in [i,j]]
assert all(v*v==L*U0+C for v,(L,C) in zip(lifts,DD));P0=(kk*U0,kk*prod(lifts));assert P0[1]**2==P0[0]**3+JA*P0[0]**2+JB*P0[0]+JC
Q=mul(3,P0,JA,JB);Z=Q[0]/kk
assert (Z.numer.degree(),Z.denom.degree())==(132,132)
for L,C in DD:
 h=L*Z+C;n,den=K.to_sympy(h).as_numer_denom();a1,fs=S.factor_list(n,m);b1,gs=S.factor_list(den,m);assert sq(a1/b1) is not None and all(e%2==0 for f,e in fs+gs)
h=D[k0][0]*Z+D[k0][1];n,den=K.to_sympy(h).as_numer_denom();a1,fs=S.factor_list(n,m);b1,gs=S.factor_list(den,m);deg=sum(S.degree(f,m) for f,e in fs+gs if e%2);assert deg==140
print('GRAPH 132/132; REMAINING CHARACTER BRANCH DEG',deg,flush=True)
js=[]
for mm in [F(13,5),F(4),F(5)]:
 t=sq(val(Z,mm));assert t is not None;aa,bb,pts=at(mm,t,[i,j]);C=matrix(aa,bb,pts,5,800);assert C[:2]==(7,3)
 print('ANCHOR',mm,t,C[:3],flush=True);js.append(aa**3*(aa**3-24*bb)**3/(bb**3*(aa**3-27*bb)))
assert len(set(js))==3
# Branch collision / degree drop chart.
for i,(L,C) in enumerate(D):
 for what,x in [('constant',C),('leading',L)]:
  print('char',i,what,'rational roots',S.ground_roots(K.to_sympy(x).as_numer_denom()[0],m),flush=True)
for i,j in combinations(range(3),2):
 f=D[i][0]*D[j][1]-D[j][0]*D[i][1];num=K.to_sympy(f).as_numer_denom()[0];print('collision',i,j,S.ground_roots(num,m),flush=True)
