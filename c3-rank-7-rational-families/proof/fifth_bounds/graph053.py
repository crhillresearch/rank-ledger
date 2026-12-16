import sympy as S
from itertools import combinations
from math import prod
import json,sys
from pathlib import Path
m=S.symbols('m');K=S.QQ.frac_field(m);M=K.gens[0]
e=M*M-3*M+1;d=3*M*M-15*M+19;q=(5*M*M-25*M+31)/e;r=(M*M-7*M+11)/e
alpha=-d/e;L=M**3-3*M*M-4*M+13;V=M**3-12*M*M+41*M-43;B=L*V/e**3;beta=4*B-q*r
RR=[K.one,q*q,r*r];D=[]
for i,R0 in enumerate(RR):
 j,k=[j for j in range(3) if j!=i];C=alpha+4*B/R0
 D.append((C*C-R0,-2*q*r*C+R0*(RR[j]+RR[k])))
def add(P,Q,A,B):
 x,y=P;u,v=Q
 l=(3*x*x+2*A*x+B)/(2*y) if P==Q else (v-y)/(u-x)
 z=l*l-A-x-u;return z,l*(x-z)-y

def graph(i,j):
 k0=3-i-j;U0=RR[k0];t0=[K.one,q,r][k0]
 DD=[(K.one,K.zero),D[i],D[j]];kk=prod(l for l,c in DD);E=[-kk*c/l for l,c in DD];A=-sum(E);B1=sum(x*y for x,y in combinations(E,2));C=-prod(E)
 ww=[t0]+[(alpha*U0+beta+4*B/RR[ii]*(U0-RR[ii]))/t0 for ii in [i,j]];assert all(w*w==l*U0+c for w,(l,c) in zip(ww,DD))
 P=(kk*U0,kk*prod(ww));assert P[1]**2==P[0]**3+A*P[0]**2+B1*P[0]+C
 Q=add(P,P,A,B1);R2=add(Q,Q,A,B1);print('DOUBLED',i,j,flush=True)
 slope=(R2[1]-P[1])/(R2[0]-P[0]);P1=add(P,R2,A,B1);rad=[]
 for ee,w in zip(E,ww):
  rr=((Q[0]-ee)**2-prod(ee-f for f in E if f!=ee))/(2*Q[1]);assert rr*rr==R2[0]-ee
  ll=P[1]+slope*(ee-P[0]);rad.append(w*ll/((P[0]-ee)*rr))
 assert all(v*v==l*P1[0]/kk+c for v,(l,c) in zip(rad,DD));t=rad[0]
 print('GRAPH',i,j,t.numer.degree(),t.denom.degree(),flush=True)
 return t

def save(i,j):
 t=graph(i,j);P=lambda f:S.Poly.from_dict(dict(f.items()),m,domain=S.QQ);N,H=map(P,(t.numer,t.denom));s=S.ilcm(N.clear_denoms()[0],H.clear_denoms()[0]);N,H=[f.mul_ground(s).set_domain(S.ZZ) for f in (N,H)];g=S.igcd(N.content(),H.content());N,H=N.exquo_ground(g),H.exquo_ground(g)
 assert N.gcd(H).degree()==0
 Path(f'map_{i}{j}.json').write_text(json.dumps([[int(x) for x in f.all_coeffs()] for f in (N,H)]))
if __name__=='__main__':
 for key in sys.argv[1:]:save(*map(int,key))
