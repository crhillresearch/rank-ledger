from pathlib import Path
import sys
OLD=Path(__file__).resolve().parent.parent
sys.path.insert(0,str(OLD/'parent'))
from certify import *
# parent exact coefficients and nine matching identities.
exec(compile((OLD/'parent'/'variable.py').read_text().split('m0=F(13,5)')[0],'variable.py','exec'))
weights=[]
for tr in W:
 data=[]
 for pol in tr:
  ix=tuple(i for i,v in enumerate(R) if sum(pol.rep.nth(j)*v**j for j in range(3))==0);assert len(ix)==2
  n,d=S.fraction(K.to_sympy(pol.rep.LC()))
  data.append((ix,[F(c) for c in S.Poly(n,m).all_coeffs()],[F(c) for c in S.Poly(d,m).all_coeffs()]))
 weights.append(data)
def ev(cs,v):
 return sum(c*v**(len(cs)-1-i) for i,c in enumerate(cs))
weights=[[(ix,(lambda n,d:lambda v:ev(n,v)/ev(d,v))(n,d)) for ix,n,d in tr] for tr in weights]
CPS=list(combinations(range(6),3))
charts=[(wi,rot,ids) for wi in range(9) for rot in range(3) for ids in CPS]
