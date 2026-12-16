from pathlib import Path
import sys,json
OLD=Path(__file__).resolve().parent.parent/'parent'
sys.path.insert(0,str(OLD))
from certify import *
exec(compile((OLD/'variable.py').read_text().split('m0=F(13,5)')[0],'variable.py','exec'))
U,lam=S.symbols('u lam')
Q=lambda cs:S.Poly.from_list(cs,U,domain=K)
a0=Q([alpha,beta]);b0=Q([-B])*prod(Q([K.one,-v]) for v in RR);h0=a0**3-27*b0
def even(tr):
 return [Q([p.rep.nth(2),p.rep.nth(0)]) for p in tr]
def dual():
 xn=(a0*a0).mul_ground(-K.one/3);yn=(-a0*xn-b0).mul_ground(K.one/2)
 rows=[]
 for i,tr in enumerate(W[6:]):
  f,g,h=even(tr);X=-(f*g+f*h+g*h);Z=(f-g)*(f-h)*(g-h);Y=(Z-a0*X-b0).mul_ground(K.one/2)
  assert Z*Z==4*X**3+a0*a0*X*X-18*a0*b0*X-4*a0**3*b0-27*b0*b0
  M0=((Y-yn).rem(h0)*(X-xn).rem(h0).invert(h0)).rem(h0);C=M0.rep.LC()/h0.rep.LC()
  L=S.Poly.from_list([-K.one,K.zero],lam,domain=K);N=L.mul_ground(M0.rep.nth(0))-S.Poly.from_list([C*h0.rep.nth(0)],lam,domain=K)
  a,b,x,y=[p.rep.nth(0) for p in [a0,b0,X,Y]];nc=L.mul_ground(y)-N.mul_ground(x);Ac=(L*L).mul_ground(x)-N*(N+L.mul_ground(a));Bc=Ac.mul_ground(x)-2*N*nc-(L*nc).mul_ground(a)-(N*L).mul_ground(b)-(L*L).mul_ground(5*a*b);disc=Ac*Ac-4*Bc*L*L
  roots=S.ground_roots(disc);assert len(roots)==2
  for l in roots:
   l=K.from_sympy(l);L=Q([K.one,-l]);N=M0*L-h0.mul_ground(C);nc=Y*L-N*X;Ac=X*L*L-N*(N+a0*L);Bc=X*Ac-2*N*nc-a0*L*nc-b0*N*L-5*a0*b0*L*L
   D0=(Ac*Ac-4*Bc*L*L).exquo(h0*h0);assert D0.degree()==2 and not D0.rep.nth(0)
   a,c=D0.rep.nth(2),D0.rep.nth(1)
   print('DUAL',i,K.to_sympy(l),S.factor(K.to_sympy(a)),S.factor(K.to_sympy(c)),flush=True)
   rows.append([i,str(K.to_sympy(l)),str(K.to_sympy(a)),str(K.to_sympy(c))])
 assert len(rows)==6
 Path('dual_variable050.json').write_text(json.dumps(rows,indent=2))
def original():
 k=S.symbols('k');out=[]
 for i,tr in enumerate(W[6:]):
  f,g,h=even(tr)
  for rot,(ff,gg,hh) in enumerate([(f,g,h),(g,h,f),(h,f,g)]):
   X=-ff*gg;Y=ff*ff*gg;a,b,x,y=[p.rep.nth(0) for p in [a0,b0,X,Y]];M0=S.Poly.from_list([K.one,K.zero],k,domain=K);n=S.Poly.from_list([y],k,domain=K)-M0.mul_ground(x);A0=S.Poly.from_list([x],k,domain=K)-M0*(M0+S.Poly.from_list([a],k,domain=K));B0=A0.mul_ground(x)-2*M0*n-n.mul_ground(a)-M0.mul_ground(b);disc=A0*A0-4*B0
   roots=S.ground_roots(disc);print('TANGENT',i,rot,len(roots),flush=True);assert len(roots)==2
   for k0 in roots:
    v=K.from_sympy(k0)
    for j,r0 in enumerate(RR):
     f0,g0,h00=[sum(p.rep.nth(s)*r0**s for s in range(p.degree()+1)) for p in [ff,gg,hh]];assert sum(w==0 for w in [f0,g0,h00])==1
     c=K.zero if not f0 else -f0-h00 if not g0 else -f0
     M0=Q([(c-v)/r0,v]);n=Y-M0*X;A0=X-M0*(M0+a0);B0=X*A0-2*M0*n-a0*n-b0*M0;D0=(A0*A0-4*B0).exquo(Q([K.one,K.zero])*Q([K.one,-r0])**2)
     assert D0.degree()<=1
     if D0.degree()!=1 or not D0.rep.nth(0):continue
     print('ORIGINAL',i,rot,j,S.factor(K.to_sympy(D0.rep.nth(1))),S.factor(K.to_sympy(D0.rep.nth(0))),flush=True)
     out.append([i,rot,j,str(k0),str(K.to_sympy(D0.rep.nth(1))),str(K.to_sympy(D0.rep.nth(0)))])
 assert len(out)==39
 Path('original_zero050.json').write_text(json.dumps(out,indent=2))
if __name__=='__main__':
 dual();original()
