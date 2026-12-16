from graph053 import *
# x(5P)=x(P)*(N/D)^2 on y^2=x(x^2+a*x+b).
x,a,b=S.symbols('x a b');Y=x*(x*x+a*x+b);p=3*x**4+4*a*x**3+6*b*x*x-b*b;f=x**6+2*a*x**5+5*b*x**4-5*b*b*x*x-2*a*b*b*x-b**3;g=32*Y**2*f-p**3
v=-64*a**3*b*x**7+16*a**2*b**4*x**2-240*a**2*b**2*x**6-160*a**2*b*x**8+20*a*b**5*x+80*a*b**4*x**3-360*a*b**3*x**5-368*a*b**2*x**7-140*a*b*x**9+5*b**6+62*b**5*x**2-105*b**4*x**4-300*b**3*x**6-125*b**2*x**8-50*b*x**10+x**12
assert S.expand(g*g-8*(x*x+a*x+b)*f*p*(g-4*f*f)-v*v)==0
P=lambda f:S.Poly.from_dict(dict(f.items()),m,domain=S.QQ)
def ratio(a0,b0):
 A,H=P(a0.numer),P(a0.denom);B,J=P(b0.numer),P(b0.denom);C=H.lcm(J);A=A*C.exquo(H);B=B*C.exquo(J)
 powers=lambda f:[f**i for i in range(13)]
 aa,bb,cc=map(powers,(A,B,C));out=[]
 for z in (v,g):
  out.append(sum((aa[i]*bb[j]*cc[12-i-j]).mul_ground(c) for (i,j),c in S.Poly(z.subs(x,1),a,b).terms()))
 return K.field.new(*(K.field.ring.from_dict(f.as_dict()) for f in out))
def direct(i,j):
 k0=3-i-j;u=RR[k0];t0=[K.one,q,r][k0];DD=[(K.one,K.zero),D[i],D[j]];roots=[-c/l for l,c in DD];ww=[t0]+[(alpha*u+beta+4*B/RR[ii]*(u-RR[ii]))/t0 for ii in [i,j]]
 assert all(w*w==l*u+c for w,(l,c) in zip(ww,DD))
 rad=[]
 for z,w in zip(roots,ww):
  s,t=[z-y for y in roots if y!=z];xx=u-z
  rad.append(w*ratio((s+t)/xx,s*t/(xx*xx)));print('RADICAL',i,j,len(rad),rad[-1].numer.degree(),rad[-1].denom.degree(),flush=True)
 for w,(l,c) in zip(rad,DD):
  wn,wd,ln,ld,cn,cd,tn,td=map(P,(w.numer,w.denom,l.numer,l.denom,c.numer,c.denom,rad[0].numer,rad[0].denom));assert wn**2*ld*cd*td**2==wd**2*(ln*cd*tn**2+cn*ld*td**2)
 return rad[0]
def run(key):
 i,j=map(int,key);t=direct(i,j);N,H=map(P,(t.numer,t.denom));s=S.ilcm(N.clear_denoms()[0],H.clear_denoms()[0]);N,H=[f.mul_ground(s).set_domain(S.ZZ) for f in (N,H)];c=S.igcd(N.content(),H.content());N,H=N.exquo_ground(c),H.exquo_ground(c);assert N.gcd(H).degree()==0
 Path(f'map_{key}.json').write_text(json.dumps([[int(x) for x in f.all_coeffs()] for f in (N,H)]));print('GRAPH',key,N.degree(),H.degree(),flush=True)
if __name__=='__main__':
 for key in sys.argv[1:]:run(key)
