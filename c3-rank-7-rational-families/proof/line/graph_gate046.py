from setup046 import *
import json
def coeff(m):
 e=m*m-3*m+1;d=3*m*m-15*m+19;q=(5*m*m-25*m+31)/e;r=(m*m-7*m+11)/e
 A=-d/e;B=(m**3-3*m*m-4*m+13)*(m**3-12*m*m+41*m-43)/e**3;beta=4*B-q*r;R=[F(1),q*q,r*r];D=[]
 if not B or len(set(R))!=3 or not all(R):return
 for i,R0 in enumerate(R):
  C=A+4*B/R0;D.append((C*C-R0,-2*q*r*C+R0*sum(R[j] for j in range(3) if j!=i)))
 if any(not l or not c for l,c in D) or len(set(-c/l for l,c in D))!=3:return
 return A,B,beta,R,D
def data(t,p):
 cc=coeff(F(t))
 if cc is None:return
 A,B,beta,RR,D=cc;e=F(t*t-3*t+1);q=(5*t*t-25*t+31)/e;r=(t*t-7*t+11)/e
 try:
  A,B,beta,q,r=map(lambda v:red(v,p),[A,B,beta,q,r]);RR=[red(v,p) for v in RR];D=[(red(l,p),red(c,p)) for l,c in D];ww=[[(ix,red(fun(F(t)),p)) for ix,fun in tr] for tr in weights]
 except (ValueError,ZeroDivisionError):return
 rs=[-r%p,-q%p,p-1,1,q,r]
 if not B or len(set(rs))!=6 or 0 in RR or any(not l or not c for l,c in D):return
 if len(set(-c*pow(l,-1,p)%p for l,c in D))!=3:return
 return A,B,beta,RR,D,rs,[1,q,r],ww
def graph(dd,i,j,n,p):
 A,B,beta,RR,D,rs,ts,W=dd;k0=3-i-j;DD=[(1,0),D[i],D[j]];kk=prod(l for l,c in DD)%p;E=[-kk*c*pow(l,-1,p)%p for l,c in DD];JA=-sum(E)%p;JB=sum(x*y for x,y in combinations(E,2))%p;u0=RR[k0];t0=ts[k0]
 lifts=[t0]+[(A*u0+beta+4*B*pow(RR[ii],-1,p)*(u0-RR[ii]))*pow(t0,-1,p)%p for ii in [i,j]]
 assert all(v*v%p==(l*u0+c)%p for v,(l,c) in zip(lifts,DD));P=(kk*u0%p,kk*prod(lifts)%p);assert P[1]**2%p==prod(P[0]-e for e in E)%p
 Q=mul(n,P,JA,JB,p)
 if Q is None:return
 u=Q[0]*pow(kk,-1,p)%p;tt=next((x for x in range(p) if x*x%p==u),None);assert tt is not None
 if u in RR:return
 assert all(pow((l*u+c)%p,(p-1)//2,p) in [0,1] for l,c in DD)
 a=(A*u+beta)%p;b=-B*prod(u-v for v in RR)%p
 if not b or (a**3-27*b)%p==0:return
 return tt,a,b
def values(dd,T,a,p):
 A,B,beta,RR,D,rs,ts,W=dd;out=[]
 lag={ids:[prod(T-rs[j] for j in ids if j!=i)*pow(prod(rs[i]-rs[j] for j in ids if j!=i)%p,-1,p)%p for i in ids] for ids in CPS}
 for tr in W:
  for rot in range(3):
   f,g,h=tr[rot:]+tr[:rot];ff,gg,hh=[k*prod(T-rs[j] for j in ix)%p for ix,k in [f,g,h]];assert (ff+gg+hh-a)%p==0
   sl=[0 if j in f[0] else -(A*v*v+beta)%p if j in g[0] else -f[1]*prod(v-rs[ii] for ii in f[0])%p for j,v in enumerate(rs)]
   for ids,ll in lag.items():
    mu=sum(sl[i]*w for i,w in zip(ids,ll))%p;out.append(((-ff*gg-mu*(mu+a))**2+4*ff*gg*(ff+mu)*(ff+mu+hh))%p)
 return out
def run():
 ps=[101,103,107,109,113,127,131,137,139,149];tabs={p:[dd for t in range(p) if (dd:=data(t,p)) is not None] for p in ps};sets=[]
 for i,j in combinations(range(3),2):
  for n in [3,5]:
   cand=set(range(len(charts)));tested=0
   for p in ps:
    for dd in tabs[p]:
     g=graph(dd,i,j,n,p)
     if g is None:continue
     T,a,b=g;v=values(dd,T,a,p);w=values(dd,-T%p,a,p);tested+=1
     cand={c for c in cand if pow(v[c],(p-1)//2,p)!=p-1 or pow(w[c],(p-1)//2,p)!=p-1}
    print('GATE',i,j,n,p,'tests',tested,'surviving',len(cand),flush=True)
   sets.append(cand)
 assert all(s==sets[0] for s in sets) and len(sets[0])==306
 Path('graph_survivors.json').write_text(json.dumps(sorted(sets[0])))
if __name__=='__main__':run()
