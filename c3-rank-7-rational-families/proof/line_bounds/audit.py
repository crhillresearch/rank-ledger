import sympy as S
from itertools import combinations
from math import prod
import sys
m,T=S.symbols('m T');K=S.QQ.frac_field(m);M=K.gens[0]
e=M*M-3*M+1;d=3*M*M-15*M+19;q=(5*M*M-25*M+31)/e;r=(M*M-7*M+11)/e
alpha=-d/e;L=M**3-3*M*M-4*M+13;V=M**3-12*M*M+41*M-43;B=L*V/e**3;beta=4*B-q*r
R=[-r,-q,-K.one,K.one,q,r];P=lambda cs:S.Poly.from_list(cs,T,domain=K)
A=P([alpha,K.zero,beta]);b=P([K.one]).mul_ground(-B)
for v in R:b*=P([K.one,-v])
W=[]
for flip in [False,True]:
 inds=[(0,2),(1,3),(4,5)];ww=[-L/((M-3)*e),-V/((M-3)*e),-(M-3)**2/e]
 if flip:inds=[(5-i,5-j) for i,j in inds]
 f,g,h=[(P([K.one,-R[i]])*P([K.one,-R[j]])).mul_ground(v) for (i,j),v in zip(inds,ww)]
 assert f+g+h==A and f*g*h==b;W.append((f,g,h))
charts=[(wi,rot,ids) for wi in range(2) for rot in range(3) for ids in combinations(range(6),3)]
def ev(p,t):return sum(p.rep.nth(i)*t**i for i in range(p.degree()+1))
def line(c,r0,details=False):
 wi,rot,ids=charts[c];tr=W[wi];f,g,h=tr[rot:]+tr[:rot];X=-f*g;Y=f*f*g
 slopes=[]
 for t in R:
  F,G,H=[ev(p,t) for p in (f,g,h)];assert sum(v==0 for v in [F,G,H])==1
  slopes.append(K.zero if F==0 else -F-H if G==0 else -F)
 mu=P([K.zero]);v=P([K.one])
 for i in ids:
  mu+=prod(P([K.one,-R[j]]) for j in ids if j!=i).mul_ground(slopes[i]/prod(R[i]-R[j] for j in ids if j!=i));v*=P([K.one,-R[i]])
 n=Y-mu*X;aa=X-mu*(mu+A);bb=X*aa-2*mu*n-A*n-b*mu
 D=(aa*aa-4*bb).exquo(v*v);assert D.degree()==2
 t=R[r0];w=ev(mu,t)*(ev(mu,t)+ev(A,t))/ev(v,t);assert w*w==ev(D,t) and w
 if details:return D,mu,v,aa,n
 return [D.rep.nth(i) for i in range(3)],w

def graph(key):
 c,d,r0=key;D1,w1=line(c,r0);D2,w2=line(d,r0);t=R[r0];l=D1[2]
 H=P([-l,K.zero,K.one]);N=P([D1[1]+l*t,-2*w1,t]);F=(H*H).mul_ground(D2[0])+(N*H).mul_ground(D2[1])+(N*N).mul_ground(D2[2]);assert F.rep.nth(0)==w2*w2
 _,c1,c2,c3,c4=[F.rep.nth(i) for i in range(5)]
 # Osculating parabola at (0,w2): residual quartic minus square is s^3*(j+k*s).
 B1=c1/(2*w2);B2=(c2-B1*B1)/(2*w2)
 j=c3-2*B1*B2;k=c4-B2*B2;assert k and j
 s=-j/k;w=w2+B1*s+B2*s*s
 assert w*w==ev(F,s);t=ev(N,s)/ev(H,s);v1=w1+(t-R[r0])/s
 assert v1*v1==sum(D1[i]*t**i for i in range(3));v2=w/ev(H,s);assert v2*v2==sum(D2[i]*t**i for i in range(3))
 print('GRAPH',key,t.numer.degree(),t.denom.degree(),flush=True);return t
