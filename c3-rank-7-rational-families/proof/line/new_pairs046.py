from graph_gate046 import *
import json
new=[i for i in range(len(charts)) if i not in set(json.loads(Path('graph_survivors.json').read_text()))]
assert len(new)==234
def poly_eval(f,t,p):return sum(x*pow(t,i,p) for i,x in enumerate(f))%p
def quadratics(dd,p):
 A,B,beta,RR,D,rs,ts,W=dd
 zz=[t for t in range(p) if t not in rs][:3];assert len(zz)==3
 vals=[values(dd,t,(A*t*t+beta)%p,p) for t in zz];L=[]
 for j,z in enumerate(zz):
  a,b=[w for w in zz if w!=z];den=pow((z-a)*(z-b)%p,-1,p);L.append([a*b*den%p,-(a+b)*den%p,den])
 out={}
 for c in new:
  wi,rot,ids=charts[c];d0=[v[c]*pow(prod(t-rs[j] for j in ids)**2%p,-1,p)%p for v,t in zip(vals,zz)];Q=tuple(sum(w[i]*v for w,v in zip(L,d0))%p for i in range(3));out[c]=Q
 return out
def slope_and_lift(c,r,dd,p):
 A,B,beta,RR,D,rs,ts,W=dd;wi,rot,ids=charts[c];tr=W[wi];f,g,h=tr[rot:]+tr[:rot]
 assert r not in ids and r in (set(f[0])|set(g[0]));T=rs[r]
 sl=[0 if j in f[0] else -(A*v*v+beta)%p if j in g[0] else -f[1]*prod(v-rs[ii] for ii in f[0])%p for j,v in enumerate(rs)]
 mu=sum(sl[i]*prod(T-rs[j] for j in ids if j!=i)*pow(prod(rs[i]-rs[j] for j in ids if j!=i)%p,-1,p) for i in ids)%p
 return mu*(mu+A*T*T+beta)*pow(prod(T-rs[j] for j in ids)%p,-1,p)%p
def ppadd(a,b,p):return [((a[i] if i<len(a) else 0)+(b[i] if i<len(b) else 0))%p for i in range(max(len(a),len(b)))]
def ppmul(a,b,p):
 c=[0]*(len(a)+len(b)-1)
 for i,x in enumerate(a):
  for j,y in enumerate(b):c[i+j]=(c[i+j]+x*y)%p
 return c
def newgraph(D1,D2,r,w1,w2,p,n=2):
 L=D1[2];H=[1,0,-L%p];N=[r,-2*w1%p,(D1[1]+L*r)%p]
 c=ppadd(ppadd([D2[0]*v%p for v in ppmul(H,H,p)],[D2[1]*v%p for v in ppmul(N,H,p)],p),[D2[2]*v%p for v in ppmul(N,N,p)],p)
 assert c[0]==w2*w2%p
 if not w1 or not w2:return
 f=S.Poly.from_list(c[::-1],S.Symbol('z'),modulus=p)
 if f.degree()<3 or f.gcd(f.diff()).degree():return
 e=w2;_,c1,c2,c3,c4=c;A=c2;B=(c3*c1-4*c4*e*e)%p;C=(e*e*c3*c3+c4*c1*c1-4*c4*c2*e*e)%p
 X=(c1*c1*pow(4*e*e%p,-1,p)-c2)%p;Y=-(X*c1+2*e*e*c3)*pow(2*e%p,-1,p)%p
 assert Y*Y%p==(X**3+A*X*X+B*X+C)%p
 if (A*A*B*B-4*B**3-4*A**3*C-27*C*C+18*A*B*C)%p==0:return
 Q=mul(n,(X,Y),A,B,p)
 if Q is None:return
 x,y=Q;den=(x*x-4*c4*e*e)%p
 if not den:return
 s=(2*e*y+x*c1+2*e*e*c3)*pow(den,-1,p)%p
 if not poly_eval(H,s,p):return
 W=((x*s*s-c1*s)*pow(2*e%p,-1,p)-e)%p;assert W*W%p==poly_eval(c,s,p)
 T=poly_eval(N,s,p)*pow(poly_eval(H,s,p),-1,p)%p
 assert all(pow(poly_eval(d,T,p),(p-1)//2,p) in [0,1] for d in [D1,D2]);return T
def init():
 samples=[(101,13*pow(5,-1,101)%101),(103,13*pow(5,-1,103)%103),(107,4)];ds=[]
 for p,t in samples:
  dd=data(t,p);assert dd is not None;ds.append((p,quadratics(dd,p)))
 groups={}
 for c in new:
  k=[]
  for p,q in ds:
   pol=q[c];lc=next((v for v in pol[::-1] if v),None)
   if lc is None:break
   k.append(tuple(v*pow(lc,-1,p)%p for v in pol))
  if len(k)!=len(ds):continue
  groups.setdefault(tuple(k),[]).append(c)
 reps=[cs[0] for cs in groups.values()];print('REPRESENTATIVES',len(reps),flush=True)
 def supports(c):
  wi,rot,ids=charts[c];tr=weights[wi];f,g,h=tr[rot:]+tr[:rot];return (set(f[0])|set(g[0]))-set(ids)
 pairs=[]
 for c,d in combinations(reps,2):
  for r in sorted(supports(c)&supports(d)):pairs.append((c,d,r))
 assert len(reps)==90 and len(pairs)==1782;print('PAIRS',len(pairs),flush=True);return reps,pairs
def run():
 reps,pairs=init();cand={v:set(reps)-set(v[:2]) for v in pairs};checked=0
 for p,t in [(101,13*pow(5,-1,101)%101),(103,13*pow(5,-1,103)%103),(107,4),(109,5),(113,0),(127,1),(131,4),(137,5),(139,7),(149,8),(151,9),(157,10),(163,11),(167,12),(173,13),(179,14),(181,15),(191,16),(193,17),(197,18),(199,19),(211,20),(223,21),(227,22)]:
  dd=data(t,p)
  if dd is None:continue
  D=quadratics(dd,p);rvals=dd[5];valid=0;remove=[]
  for key,surv in cand.items():
   c,d,r=key;w1=slope_and_lift(c,r,dd,p);w2=slope_and_lift(d,r,dd,p)
   assert w1*w1%p==poly_eval(D[c],rvals[r],p) and w2*w2%p==poly_eval(D[d],rvals[r],p)
   T=newgraph(D[c],D[d],rvals[r],w1,w2,p)
   if T is None or T in rvals:continue
   A,B,beta=dd[:3];a=(A*T*T+beta)%p;b=-B*prod(T-v for v in rvals)%p
   if (a**3-27*b)%p==0:continue
   valid+=1;surv.intersection_update(k for k in surv if pow(poly_eval(D[k],T,p),(p-1)//2,p)!=p-1)
   if not surv:remove.append(key)
  for key in remove:del cand[key]
  checked+=valid;print('PILOT',p,t,'valid',valid,'remaining pairs',len(cand),'third tests remaining',sum(map(len,cand.values())),flush=True)
  if not cand:break
 print('TOTAL checks',checked,'remaining pairs',len(cand),flush=True);assert checked==13986 and not cand
if __name__=='__main__':run()
