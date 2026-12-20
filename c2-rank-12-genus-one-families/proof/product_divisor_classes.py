"""finite all-divisor parity classes for the product norm curve w²=h (genus one)."""
import json,sympy as S,math
from fractions import Fraction as F
from pathlib import Path
from collections import Counter
here=Path(__file__).resolve().parent;t=S.Symbol('t');src=here/'source-family.json'
if not src.exists():src=here/'source-family.json'
A,B=map(S.sympify,(json.load(open(src,encoding='utf-8-sig'))['a_invariants'][i] for i in (1,3)));C=S.factor(A*A-4*B);d=-33994575*t*t+284943570*t+171517921
br=[F(x) for x in ('-5/24','-105/134','-37/67','23/3','-1/4','-63/353','-84/149','3/23')];cr=[F(x) for x in ('-31/115','-55/139','-55/219','-439/795')]
qseeds=json.load(open('product_norm_references.json'))['seeds'];h=S.sympify(qseeds[0]['h']);assert h==S.expand(S.prod((t-S.Rational(r))/(S.Rational(br[0])-S.Rational(r)) for r in cr))

def rat(x):return F(int(x.p),int(x.q))
def sq(x):return x>=0 and math.isqrt(x.numerator)**2==x.numerator and math.isqrt(x.denominator)**2==x.denominator

def normlin(r):return lambda x:(x-r)/(cr[0]-r)
base=[normlin(r) for r in br];dd=lambda x:F(-33994575)*x*x+284943570*x+171517921;base.append(lambda x:dd(x)/dd(cr[0]))
# Reference branch r1 (not the normalization branch r0). One infinity correction and two generators of rational Pic[2].
ref=cr[1];extra=cr[2:];hf=[rat(S.diff(h,t).subs(t,S.Rational(r))) for r in cr]
assert all(x for x in hf)
rows=[];bad=Counter()
for mask in range(512):
 inds=[i for i in range(9) if mask>>i&1]
 for tors in range(4):
  powers={r:0 for r in cr};powers[ref]-=(mask&255).bit_count()%2
  for j,r in enumerate(extra):
   if tors>>j&1:powers[r]+=1;powers[ref]-=1
  checks=[];ok=True
  for i,r in enumerate(cr):
   v=F(1)
   for j in inds:v*=base[j](r)
   for r1,m in powers.items():
    if m:v*=((F(1) if r==r1 else r-r1)/(cr[0]-r1))**m
   # at branch r0 k always normalized to 1. Norm unit must be square after removing (-h)^valuation.
   v*=(-hf[i])**powers[r]
   if not sq(v):bad[i]+=1;ok=False;break
   checks.append(str(v))
  if not ok:continue
  k=S.prod((t-S.Rational(br[i]))/(S.Rational(cr[0])-S.Rational(br[i])) if i<8 else d/d.subs(t,S.Rational(cr[0])) for i in inds)*S.prod(((t-S.Rational(r))/(S.Rational(cr[0])-S.Rational(r)))**m for r,m in powers.items() if m)
  k=S.sympify(k);assert S.cancel(k.subs(t,S.Rational(cr[0])))==1
  rows.append({'mask':mask,'tors':tors,'k':str(S.factor(k)),'branch_norm_checks':checks})
print('classes',2048,'branch-excluded',sum(bad.values()),'survivors',len(rows),'branch breakdown',bad,flush=True)
print('masks',[(r['mask'],r['tors']) for r in rows],flush=True)
json.dump({'total':2048,'excluded':dict(bad),'survivors':rows},open('product_divisor_classes.json','w'),indent=2)
