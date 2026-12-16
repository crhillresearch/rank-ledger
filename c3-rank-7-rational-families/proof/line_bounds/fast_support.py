from audit import *
import json
from pathlib import Path
from math import gcd

def run(c):
 t=graph((0,c,3));P=lambda f:S.Poly(f,m,domain=S.ZZ);N,H=[S.Poly.from_dict(dict(f.items()),m,domain=S.ZZ) for f in (t.numer,t.denom)]
 assert N.gcd(H).degree()==0 and gcd(int(N.content()),int(H.content()))==1
 ee,dd,qq,rr,LL,VV=map(P,[m*m-3*m+1,3*m*m-15*m+19,5*m*m-25*m+31,m*m-7*m+11,m**3-3*m*m-4*m+13,m**3-12*m*m+41*m-43])
 a=-dd*ee**2*N**2+(4*LL*VV-qq*rr*ee)*H**2
 bs=[LL,VV,ee,N-H,N+H,ee*N-qq*H,ee*N+qq*H,ee*N-rr*H,ee*N+rr*H];b=-LL*VV*ee**2*prod(bs[3:]);fs={}
 for i,f in enumerate(bs):
  _,fac=S.factor_list(f)
  print('FACT',c,i,[(g.degree(),k) for g,k in fac],flush=True)
  for g,k in fac:
   key=tuple(g.all_coeffs());fs[key]=fs.get(key,0)+k*(2 if i==2 else 1)
 for key,k in list(fs.items()):
  g=S.Poly.from_list(key,m,domain=S.ZZ);assert g.content()==1 and g.LC()>0
  for _ in range(k//3):
   if a.prem(g)!=0:break
   a=a.exquo(g);b=b.exquo(g**3);fs[key]-=3
 ac,bc=int(a.content()),int(b.content());s=1
 for p,k in S.factorint(abs(ac)).items():
  j=0;v=bc
  while v%p==0:v//=p;j+=1
  s*=p**min(k,j//3)
 a=a.exquo_ground(s);b=b.exquo_ground(s**3);h=a**3-27*b
 fs={key:k for key,k in fs.items() if k};polys=[S.Poly.from_list(key,m,domain=S.ZZ) for key in fs];bb=prod(g**k for g,k in zip(polys,fs.values()));assert b==bb.mul_ground(b.LC()//bb.LC())
 print('SUPPORT',c,'deg',a.degree(),b.degree(),h.degree(),'contents',a.content(),b.content(),h.content(),'gcd',a.gcd(b).degree(),'factors',len(fs),'multiplicities',[(g.degree(),k) for g,k in zip(polys,fs.values())],flush=True)
 data={k:[int(v) for v in f.all_coeffs()] for k,f in [('a',a),('b',b),('h',h)]};path=Path('support_%s.json'%c)
 if path.exists():
  old=json.load(open(path));assert all(old[k]==data[k] for k in data)
 path.write_text(json.dumps(data));Path('factors_%s.json'%c).write_text(json.dumps([list(map(int,key)) for key in fs]));Path('h%s.txt'%c).write_text('\n'.join(map(str,data['h'][::-1]))+'\n')
if __name__=='__main__':
 for c in map(int,sys.argv[1:]):run(c)
