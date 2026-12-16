from generate import *
from collections import defaultdict
rows=json.loads(Path('original_zero050.json').read_text())
new=[tuple(K.from_sympy(S.sympify(s)) for s in row[4:]) for row in rows]
dualrows=json.loads(Path('dual_variable050.json').read_text())
dualD=[tuple(K.from_sympy(S.sympify(s)) for s in row[2:]) for row in dualrows]
allD=D+dualD+new
def sqrtK(v):
 if not v:return K.zero
 n,d=K.to_sympy(v).as_numer_denom();c,fs=S.factor_list(n,m);b,gs=S.factor_list(d,m);cc=sq(F(c/b))
 if cc is None or any(e%2 for f,e in fs+gs):return None
 root=K.from_sympy(S.Rational(cc)*prod(f**(e//2) for f,e in fs)/prod(f**(e//2) for f,e in gs));assert root*root==v;return root
classes=defaultdict(list)
for i,(L,C) in enumerate(allD):classes[str(K.to_sympy(C/L))].append(i)
assert len(classes)==27
for vv in classes.values():
 for i in vv[1:]:assert sqrtK(allD[i][0]/allD[vv[0]][0]) is not None
reps=[v[0] for v in classes.values()];newrep=[i for i in reps if i>=9]
assert newrep==[9,10,11,12,14,15,22,23,24,25,27,29,35,36,37,38,39,40]
seeds={i:{j:w for j,u in enumerate(RR) if (w:=sqrtK(allD[i][0]*u+allD[i][1]))} for i in reps}
assert [i for i in reps if len(seeds[i])==3]==[10,23,37]
assert all(not seeds[i] for i in range(3,9))
print('27 distinct marked branch polynomials, 18 new original classes; cusp lifts',[(i,list(ss)) for i,ss in seeds.items()],flush=True)
def evalrow(i,mm):
 wi,rot,j,k0,L0,C0=rows[i];tr=W[wi+6];tr=tr[rot:]+tr[:rot];P=lambda p:S.Poly(p,U,domain=S.QQ)
 f,g,h=[P(val(pol.rep.nth(2),mm)*U+val(pol.rep.nth(0),mm)) for pol in tr];aa=f+g+h;bb=f*g*h;X=-f*g;Y=f*f*g;r0=val(RR[j],mm);f0,g0,h00=[p.eval(r0) for p in [f,g,h]];c=F(0) if not f0 else -F(f0+h00) if not g0 else -F(f0);v=val(K.from_sympy(S.sympify(k0)),mm);M0=P(v+(c-v)/r0*U);n=Y-M0*X;A0=X-M0*(M0+aa);B0=X*A0-2*M0*n-aa*n-bb*M0;D0=(A0*A0-4*B0).exquo(P(U*(U-r0)**2));assert D0==P(val(K.from_sympy(S.sympify(L0)),mm)*U+val(K.from_sympy(S.sympify(C0)),mm))
 return M0,n,A0,D0,r0
def addpoint(data,t):
 M0,n,A0,D0,r0=data;u=t*t;w=sq(F(D0.eval(u)));assert w is not None;x=(-F(A0.eval(u))+t*(u-r0)*w)/2;y=F(M0.eval(u))*x+F(n.eval(u));return x,y
def cert7():
 for i,j in combinations([10,23,37],2):
  js=[]
  for mm in [F(13,5),F(4)]:
   l,c=[val(v,mm) for v in allD[i]];L,C=[val(v,mm) for v in allD[j]];k=l*L;es=[F(0),-L*c,-l*C];A0=-sum(es);B0=es[1]*es[2];u0=val(RR[0],mm);t0=sq(u0);P0=(k*u0,k*t0*sq(l*u0+c)*sq(L*u0+C));assert P0[1]**2==prod(P0[0]-e for e in es)
   P0=mul(3,P0,A0,B0);assert P0 is not None;t=sq(P0[0]/k);assert t and t*t not in [val(v,mm) for v in RR]
   assert sq(l*t*t+c) is not None and sq(L*t*t+C) is not None
   a,b,pts=at(mm,t,[]);pts += [addpoint(evalrow(i-9,mm),t),addpoint(evalrow(j-9,mm),t)];C0=matrix(a,b,pts,5,500);print('NEW RANK',i,j,mm,t,C0[:2],flush=True);assert C0[:2]==(7,3);js.append(a**3*(a**3-24*b)**3/(b**3*(a**3-27*b)))
  assert len(set(js))==2
def cert6():
 mm=F(13,5)
 for ids in classes.values():
  if ids[0]<9:continue
  data=[evalrow(i-9,mm) for i in ids];D0=data[0][3];rr=[F(1),val(q,mm),val(r,mm)];anchors=[(t,w) for t in rr if (w:=sq(F(D0.eval(t*t))))];assert anchors
  t,w=anchors[0];L=F(D0.nth(1))
  for k in [F(0),F(1),F(2),F(-3),F(11,7)]:
   if k*k==L:continue
   tt=t+(2*L*t-2*w*k)/(k*k-L);ww=w+k*(tt-t);assert ww*ww==F(D0.eval(tt*tt))
   if tt*tt in [0,*[v*v for v in rr]]:continue
   a,b,pts=at(mm,tt,[]);pts.extend(addpoint(d0,tt) for d0 in data);C0=matrix(a,b,pts,5,800)
   if C0[:2]==(6,3):break
  assert C0[:2]==(6,3);print('RANK6',ids,tt,C0[:2],flush=True)
if __name__=='__main__':cert7();cert6()
