# Exact rational graph reconstruction, support factorization, and rank bound.
# First run tangency/generate.py in its own directory.
from pathlib import Path
import json,sys
OLD=Path(__file__).resolve().parent.parent
sys.path.insert(0,str(OLD/'parent'))
from certify import *
from sympy.polys.galoistools import gf_ddf_zassenhaus,gf_gcd,gf_diff,gf_monic
from sympy import ZZ
exec(compile((OLD/'parent'/'variable.py').read_text().split('m0=F(13,5)')[0],'variable.py','exec'))
rows=json.loads((OLD/'tangency'/'original_zero050.json').read_text())
new=[tuple(K.from_sympy(S.sympify(s)) for s in row[4:]) for row in rows]
def sqrtK(v):
 n,d=K.to_sympy(v).as_numer_denom();c,fs=S.factor_list(n,m);b,gs=S.factor_list(d,m);cc=sq(F(c/b));assert cc is not None and all(j%2==0 for f,j in fs+gs)
 z=K.from_sympy(S.Rational(cc)*prod(f**(j//2) for f,j in fs)/prod(f**(j//2) for f,j in gs));assert z*z==v;return z
KEYS=[(0,1,3),(0,2,3),(1,2,3),(10,23),(10,37),(23,37)]
def graph(key):
 if len(key)==3:
  i,j,n=key;U0=RR[3-i-j];DD=[(K.one,K.zero),D[i],D[j]]
 else:
  i,j=key;n=3;U0=K.one;DD=[(K.one,K.zero),new[i-9],new[j-9]]
 kk=prod(l for l,c in DD);E=[-kk*c/l for l,c in DD];JA=-sum(E);JB=sum(x*y for x,y in combinations(E,2));JC=-prod(E);ww=[sqrtK(l*U0+c) for l,c in DD];P0=(kk*U0,kk*prod(ww));assert P0[1]**2==P0[0]**3+JA*P0[0]**2+JB*P0[0]+JC
 Q=mul((n-1)//2,P0,JA,JB);R2=mul(2,Q,JA,JB);slope=(R2[1]-P0[1])/(R2[0]-P0[0]);P1=add(P0,R2,JA,JB);rad=[]
 for ee,w in zip(E,ww):
  rr=((Q[0]-ee)**2-prod(ee-f for f in E if f!=ee))/(2*Q[1]);assert rr*rr==R2[0]-ee
  ll=P0[1]+slope*(ee-P0[0]);rad.append(w*ll/((P0[0]-ee)*rr))
 assert all(v*v==l*P1[0]/kk+c for v,(l,c) in zip(rad,DD));tt=rad[0]
 print('GRAPH',key,'degree',tt.numer.degree(),tt.denom.degree(),flush=True)
 Path('graph051_'+ '_'.join(map(str,key))+'.json').write_text(json.dumps([str(K.to_sympy(v)) for v in rad]))
 return tt
def support(key,t):
 P=lambda f:S.Poly(f,m,domain=S.QQ)
 N,H=map(P,S.fraction(K.to_sympy(t)));e=P(m*m-3*m+1);d=P(3*m*m-15*m+19);q=P(5*m*m-25*m+31);r=P(m*m-7*m+11);L=P(m**3-3*m*m-4*m+13);M=P(m**3-12*m*m+41*m-43)
 aa=-d*e*e*N*N+(4*L*M-q*r*e)*H*H;bs=[L,M,e,N-H,N+H,e*N-q*H,e*N+q*H,e*N-r*H,e*N+r*H];bb=-L*M*e**2*prod(bs[3:]);fac={}
 for f in bs:
  c,fs=S.factor_list(f)
  for g,k in fs:
   g=g.clear_denoms()[1].primitive()[1];fac[str(g.as_expr())]=g
 def ord(f,g):
  n=0
  while f.rem(g).is_zero:f=f.exquo(g);n+=1
  return n
 for g in fac.values():
  va,vb=ord(aa,g),ord(bb,g);n=min(va,vb//3)
  if n:aa=aa.exquo(g**n);bb=bb.exquo(g**(3*n))
 ac,bc=F(aa.content()),F(bb.content());assert ac.denominator==bc.denominator==1
 bf=S.factorint(abs(bc.numerator));s=prod(int(p)**min(j,bf.get(p,0)//3) for p,j in S.factorint(abs(ac.numerator)).items());aa=aa.mul_ground(F(1,s));bb=bb.mul_ground(F(1,s**3));hh=aa**3-27*bb
 supp=[g for g in fac.values() if bb.rem(g).is_zero]
 assert aa.gcd(bb).degree()==0 and aa.degree()*3==bb.degree()==hh.degree() and aa.content()==hh.content()==1 and bb.content() in [2,8]
 assert all(f.clear_denoms()[0]==1 and f.primitive()[0]==1 and f.is_irreducible for f in supp)
 print('SUPPORT',[(g.degree(),ord(aa,g),ord(bb,g)) for g in supp],flush=True)
 print('DEGREES',aa.degree(),bb.degree(),hh.degree(),'contents',aa.content(),bb.content(),flush=True)
 key='_'.join(map(str,key));Path('support051_'+key+'.json').write_text(json.dumps({'a':str(aa.as_expr()),'b':str(bb.as_expr()),'support':[str(g.as_expr()) for g in supp]}));Path('h051_'+key+'.coeffs').write_text('\n'.join(str(hh.nth(i)) for i in range(hh.degree()+1)))
 return aa,bb,hh,supp
def ev(f,x,p):
 y=0
 for c in f:y=(y*x+c)%p
 return y
def first_image(aa,bb,hh,fs,key):
 n=len(fs)+1;basis={};rows=[]
 co=lambda f:[int(c) for c in f.all_coeffs()];cs=[co(f) for f in [aa,bb,hh,hh.diff()]+fs]
 for p in S.primerange(7,1600):
  if p%3!=1:continue
  zeta=next(z for z in range(2,p) if pow(z,3,p)==1);powers=[1,zeta,zeta*zeta%p];av,bv,hv,hp,*gg=[[c%p for c in f] for f in cs]
  for t in range(p):
   if ev(hv,t,p) or not ev(hp,t,p) or not ev(av,t,p) or not ev(bv,t,p):continue
   v=[2]+[ev(f,t,p) for f in gg]
   if not all(v):continue
   row=[powers.index(pow(c,(p-1)//3,p)) for c in v];z=row[:]
   for j in range(n):
    if not z[j]:continue
    if j in basis:z=[(a-z[j]*b)%3 for a,b in zip(z,basis[j])]
    else:basis[j]=[a*pow(z[j],-1,3)%3 for a in z];rows.append((p,t,row));break
  if len(basis)>=n-8:break
 assert n-len(basis)==8
 Path('local051_'+key+'.json').write_text(json.dumps({'rows':rows,'nullity':n-len(basis)},indent=2))
 print('FIRST IMAGE',n,len(basis),n-len(basis),flush=True)
def irreducible_h(hh,key):
 # Same DDF algorithm as the executed C++ verifier; this Python variant
 # is a consolidated replay option. See REPORT for actual C++ receipts.
 ps=[11,13] if len(key)==3 else [13,37,41] if key!=(10,37) else [13,29,31,37,41]
 poss=set(range(hh.degree()+1));splitposs=poss.copy()
 for p in ps:
  f=[int(v)%p for v in hh.all_coeffs()];assert f[0];f=gf_monic(f,p,ZZ)[1];assert gf_gcd(f,gf_diff(f,p,ZZ),p,ZZ)==[1]
  ds=[]
  for g,d in gf_ddf_zassenhaus(f,p,ZZ):assert (len(g)-1)%d==0;ds += [d]*((len(g)-1)//d)
  v={0}
  for d in ds:v|={i+d for i in v}
  poss&=v
  if p%3==1:splitposs&=v
  print('DDF',p,ds,flush=True)
 assert poss=={0,hh.degree()} and hh.degree()//2 not in splitposs
def dual_unit(aa,bb,hh,fs):
 f=fs[0];assert f.is_irreducible and f.degree()==3 and bb.rem(f).is_zero and aa.gcd(f).degree()==0
 p=13;t=0;z=3
 assert f.eval(t)%p==0 and f.diff().eval(t)%p and aa.eval(t)%p and pow(z,3,p)==1 and pow(z,(p-1)//3,p)!=1
 print('DUAL UNIT EXCLUSION',p,t,z)
if __name__=='__main__':
 key=tuple(map(int,sys.argv[1:]));assert key in KEYS
 t=graph(key);aa,bb,hh,fs=support(key,t);first_image(aa,bb,hh,fs,'_'.join(map(str,key)));irreducible_h(hh,key);dual_unit(aa,bb,hh,fs)
 print('UPPER RANK 7; inherited rank-7 lower bound and exact C3 certificates in line/050')
