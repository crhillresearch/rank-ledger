from new_pairs046 import *
z=S.symbols('z')
def exact_line(c,mm):
 wi,rot,ids=charts[c];tr=W[wi];f,g,h=tr[rot:]+tr[:rot];rr=[val(v,mm) for v in R];ff,gg,hh=[S.Poly.from_list([val(pol.rep.nth(j),mm) for j in range(2,-1,-1)],T,domain=S.QQ) for pol in [f,g,h]];X=-ff*gg;Y=ff*ff*gg;aa=ff+gg+hh;bb=ff*gg*hh;sl=[]
 for t in rr:
  f0,g0,h0=[p.eval(t) for p in [ff,gg,hh]];assert sum(v==0 for v in [f0,g0,h0])==1
  sl.append(0 if f0==0 else -f0-h0 if g0==0 else -f0)
 M=S.Poly(S.interpolate([(rr[i],sl[i]) for i in ids],T),T,domain=S.QQ);V=S.Poly(prod(T-rr[i] for i in ids),T,domain=S.QQ);n=Y-M*X;A0=X-M*(M+aa);B0=X*A0-2*M*n-aa*n-bb*M;D0=(A0*A0-4*B0).exquo(V*V);assert D0.degree()<=2
 return D0,M,V,A0,n,rr,aa,bb
def certify_pair(key,mm):
 c,d,r=key;d1,m1,v1,A1,n1,rr,a,b=exact_line(c,mm);d2,m2,v2,A2,n2,rr2,a2,b2=exact_line(d,mm);assert rr==rr2 and a==a2 and b==b2
 if d1.degree()!=2 or d2.degree()!=2:return None
 R0=rr[r];w1=sq(F(d1.eval(R0)));w2=sq(F(d2.eval(R0)))
 if not w1 or not w2:return None
 L=F(d1.nth(2));H=S.Poly(1-L*z*z,z,domain=S.QQ);N=S.Poly(R0-2*w1*z+(F(d1.nth(1))+L*R0)*z*z,z,domain=S.QQ)
 D=H*H*F(d2.nth(0))+N*H*F(d2.nth(1))+N*N*F(d2.nth(2));assert D.nth(0)==w2*w2
 if D.degree()!=4 or D.gcd(D.diff()).degree():return None
 e=w2;_,c1,c2,c3,c4=[F(D.nth(j)) for j in range(5)];A=c2;B=c3*c1-4*c4*e*e;C=e*e*c3*c3+c4*c1*c1-4*c4*c2*e*e
 X=c1*c1/(4*e*e)-c2;Y=-(X*c1+2*e*e*c3)/(2*e);assert Y*Y==X**3+A*X*X+B*X+C
 P=mul(2,(X,Y),A,B)
 if P is None:return None
 x,y=P;den=x*x-4*c4*e*e
 if not den:return None
 s=(2*e*y+x*c1+2*e*e*c3)/den;w=(x*s*s-c1*s)/(2*e)-e;assert w*w==F(D.eval(s))
 if not H.eval(s):return None
 t=F(N.eval(s))/F(H.eval(s));assert sq(F(d1.eval(t))) is not None and sq(F(d2.eval(t))) is not None
 if t in rr:return None
 aa,bb,pts=at(mm,t,[])
 for Di,Mi,Vi,Ai,ni in [(d1,m1,v1,A1,n1),(d2,m2,v2,A2,n2)]:
  x=(-F(Ai.eval(t))+F(Vi.eval(t))*sq(F(Di.eval(t))))/2;y=F(Mi.eval(t))*x+F(ni.eval(t));assert y*y+aa*x*y+bb*y==x**3;pts.append((x,y))
 cert=matrix(aa,bb,pts,5,1000)
 if cert[:2]!=(7,3):return None
 j=aa**3*(aa**3-24*bb)**3/(bb**3*(aa**3-27*bb));return t,j,cert[:3]
if __name__=='__main__':
 reps,pairs=init();n=0
 for key in pairs[:30]:
  try:ans=[certify_pair(key,mm) for mm in [F(13,5),F(4),F(5)]]
  except (ValueError,ZeroDivisionError):continue
  if not all(ans) or len(set(a[1] for a in ans))!=3:continue
  print('NEW GRAPH',key,[charts[c] for c in key[:2]],'rank7 gcd3 anchors',[(str(a[0]),a[2][:2]) for a in ans],flush=True);n+=1
  if n==5:break
 print('TOTAL CERTIFIED',n,flush=True);assert n==5
