"""Replay exact section and specialization certificates and branch comparisons."""
import json, sympy as s
from fractions import Fraction as F
from math import gcd,isqrt,lcm
from itertools import combinations
v,u,q,Z=s.symbols('v u q Z')
A=1-8*v+16*v*v-16*v**3+8*v**4;B=16*v**4*(v-1)**4
def E(a,b,x):return x*(x*x+a*x+b)
def evalf(f,t,r):return F(s.sympify(f).subs(t,s.Rational(r)))
def sq(x):return x>=0 and isqrt(x.numerator)**2==x.numerator and isqrt(x.denominator)**2==x.denominator
def red(x,p):x=F(x);return x.numerator*pow(x.denominator,-1,p)%p
def add(P,Q,a,b,p=None):
    if P is None:return Q
    if Q is None:return P
    x,y=P;z,w=Q
    if p is not None:
        if x==z and (y+w)%p==0:return None
        m=((3*x*x+2*a*x+b)*pow(2*y,-1,p) if x==z else (w-y)*pow(z-x,-1,p))%p
        X=(m*m-a-x-z)%p
        return X,(m*(x-X)-y)%p
    if x==z and y+w==0:return None
    m=(3*x*x+2*a*x+b)/(2*y) if x==z else (w-y)/(z-x)
    X=m*m-a-x-z
    return X,m*(x-X)-y
def mul(P,n,a,b,p=None):
    R=None
    while n:
        if n&1:R=add(R,P,a,b,p)
        P=add(P,P,a,b,p);n//=2
    return R
def disc(a,b,c):return a*a*b*b-4*b**3-4*a**3*c-27*c*c+18*a*b*c
def j(a,b,c):
    return 256*(a*a-3*b)**3/disc(a,b,c)
def count(a,b,c,p):
    aa,bb,cc=map(lambda x:red(x,p),(a,b,c))
    assert disc(aa,bb,cc)%p!=0 and p>2
    sq={i*i%p for i in range(p)}
    return p+1+sum(0 if z==0 else 1 if z in sq else -1 for x in range(p) if (z:=(x**3+aa*x*x+bb*x+cc)%p) is not None)
def rank_sample(a,b,points,T):
    assert all(y*y==E(a,b,x) for x,y in points)
    assert T[1]**2==E(a,b,T[0]) and mul(T,4,a,b)==(F(0),F(0)) and mul(T,8,a,b) is None
    rows=[];cs=[];tg=0
    for p in map(int,s.primerange(5,251)):
        if any(z.denominator%p==0 for z in (a,b)) or red(b,p)*red(a*a-4*b,p)%p==0:continue
        n=count(a,b,0,p);cs.append([p,n]);tg=gcd(tg,n)
        if n%3 or not n%9 or any(z.denominator%p==0 for P in points for z in P):continue
        aa,bb=red(a,p),red(b,p)
        PP=[mul(tuple(red(z,p) for z in P),n//3,aa,bb,p) for P in points]
        g=next((P for P in PP if P is not None),None)
        if g is None:continue
        lut={mul(g,i,aa,bb,p):i for i in range(3)}
        assert all(P in lut for P in PP)
        row=[lut[P] for P in PP]
        rows.append(dict(p=p,order=n,row=row))
    assert tg==8
    for p0,_ in cs:
        assert gcd(*(n for p,n in cs if p!=p0))%p0!=0
    witness=next(rr for rr in combinations(rows,3) if int(s.Matrix([r['row'] for r in rr]).det())%3)
    return dict(torsion=8,counts=cs,rank3_rows=witness,det=int(s.Matrix([r['row'] for r in witness]).det()))
def base_cert(a,b,c,P):
    assert P[1]**2==P[0]**3+a*P[0]**2+b*P[0]+c
    cs=[]
    for p in map(int,s.primerange(5,100)):
        if any(x.denominator%p==0 for x in (a,b,c)) or red(disc(a,b,c),p)==0:continue
        cs.append((p,count(a,b,c,p)))
    g=gcd(*(n for _,n in cs))
    for p0,_ in cs:
        assert gcd(*(n for p,n in cs if p!=p0))%p0!=0
    p=next(p for p,n in cs if all(z.denominator%p for z in P) and mul(tuple(red(z,p) for z in P),g,red(a,p),red(b,p),p) is not None)
    return dict(j=str(j(a,b,c)),torsion_bound=g,witness=[p,list(mul(tuple(red(z,p) for z in P),g,red(a,p),red(b,p),p))])
def branch_poly(roots):return s.Poly(s.prod(v-s.Rational(r) for r in roots),v).monic().as_expr()
def primitive(P):
    p=s.Poly(P,v,domain=s.QQ)
    p=p.clear_denoms()[1].primitive()[1]
    return p.as_expr() if p.LC()>0 else -p.as_expr()
def branch_key(P):
    P=primitive(P);R=primitive(P.subs(v,1-v))
    return min(tuple(map(int,s.Poly(P,v).all_coeffs())),tuple(map(int,s.Poly(R,v).all_coeffs())))
def j_quartic_split(roots):
    a,b,c,d=map(F,roots)
    x=(a-c)*(b-d)/((a-d)*(b-c))
    return F(256)*(1-x+x*x)**3/(x*x*(1-x)**2)
# The replay uses the published branch loci.
old=[['-1/8','1/10','1/3','3'],['-2','-1/8','1/3','3'],['-2','1/10','1/3','3']]
oldjs=[str(j_quartic_split(r)) for r in old]
assert oldjs==['448768940946481/252430880625','3550014724/1334025','1499221444/189225']
oldpolys=[branch_poly(r) for r in old]
out=[]
for label,r in zip(('A','B'),json.load(open('data/families-ab.json'))):
    ds=[];points=[]
    t=F(r['parameter']);a=evalf(A,v,t);b=evalf(B,v,t)
    for sec in r['formulas']:
        d,x,y=map(s.sympify,(sec['d'],sec['x'],sec['y_over_sqrt_d']))
        assert s.cancel(E(A,B,x)-d*y*y)==0
        ds.append(d)
        e=evalf(d,v,t);assert sq(e) and e>0
        rt=F(isqrt(e.numerator),isqrt(e.denominator))
        points.append((evalf(x,v,t),rt*evalf(y,v,t)))
    # Verify branch independence as 3 binary incidence vectors.
    roots=sorted(set.union(*(set(s.roots(d,v)) for d in ds)))
    assert len(roots)==4 and all(r0.is_Rational for r0 in roots)
    masks=[sum(1<<i for i,r0 in enumerate(roots) if d.subs(v,r0)==0) for d in ds]
    H={0}
    for m in masks:H|={x^m for x in H}
    assert len(H)==8
    T=(evalf(-4*v**3*(v-1),v,t),evalf(4*v**3*(v-1)*(2*v-1),v,t))
    data=rank_sample(a,b,points,T)
    br=branch_poly(roots);base=r['base'];ba,bb,bc=map(F,(base['a'],base['b'],base['c']))
    # Identify the four-place character and its exact cubic model.
    four=s.sympify(base['four_character'])
    def square_function(expr):
        num,den=s.fraction(s.cancel(expr))
        cn,fn=s.factor_list(num,v)
        cd,fd=s.factor_list(den,v)
        return sq(F(cn)/F(cd)) and all(e%2==0 for _,e in fn+fd)
    assert any(square_function(s.prod(ds[i] for i in I)/four)
               for k in range(1,4) for I in combinations(range(3),k))
    r0=roots[0]
    cubic=s.Poly(s.cancel(v**4*four.subs(v,r0+1/v)),v)
    L=F(cubic.nth(3))
    assert (F(cubic.nth(2)),L*F(cubic.nth(1)),L*L*F(cubic.nth(0)))==(ba,bb,bc)
    assert L/(t-F(r0))==F(base['point'][0])
    assert F(base['point'][1])**2==L*L*evalf(four,v,t)/(t-F(r0))**4
    bcdata=base_cert(ba,bb,bc,tuple(map(F,base['point'])))
    assert bcdata['j']==base['j']==str(j_quartic_split(roots))
    out.append(dict(name=label,branch=str(primitive(br)),key=branch_key(br),base=bcdata,sample_v=str(t),sample_j=str(j(a,b,F(0))),sample=data))
    print(label,'rank3 det',data['det'],'base j',bcdata['j'],flush=True)
# C: use independent symbolic point and torsion checks on scaled model.
r=json.load(open('data/family-c.json'));V=s.sympify(r['v']);D=s.sympify(r['D'])
N,M=s.fraction(V);aa,bb=map(s.sympify,r['curve'])
assert s.cancel(aa-M**4*A.subs(v,V))==0 and s.cancel(bb-M**8*B.subs(v,V))==0
assert s.discriminant(D,u)!=0
for i,sec in enumerate(r['sections']):
    x,y=map(s.sympify,(sec['x'],sec['y']))
    assert s.cancel(E(aa,bb,x)-y*y*(D if i==2 else 1))==0
assert s.cancel(s.sympify(r['torsion_T'][1])**2-E(aa,bb,s.sympify(r['torsion_T'][0])))==0
# Verify actual v-map and non-rational branch support using w quotient.
w=s.Symbol('w');W=-(u-28)*(u+28)/(2*(u-63))
assert s.cancel(V-(28-6*W)/(W*W+28))==0
D1=w*w+126*w+784;D2=w*w-s.Rational(9,2)*w+1
assert s.cancel(D1.subs(w,W)-(u*u-126*u+784)**2/(4*(u-63)**2))==0
assert s.cancel(D2.subs(w,W)-D/(4*(u-63)**2))==0
g=14*(w+6)/(3*w-14)
assert s.cancel(g.subs(w,g)-w)==0
assert s.cancel((28-6*g)/(g*g+28)-(28-6*w)/(w*w+28))==0
assert s.cancel(D1.subs(w,g)/D2-(112/(3*w-14))**2)==0
P=v*(w*w+28)-(28-6*w)
norm=s.resultant(P,D1,w);assert s.expand(norm-12544*(81*v*v-81*v+4))==0
assert s.expand(s.discriminant(P,w)-4*(-28*v*v+28*v+9))==0
assert s.expand(s.resultant(P,D2,w)-16*(81*v*v-81*v+4))==0
vmap=(28-6*w)/(w*w+28)
assert s.cancel(D1*D2/((81*v*v-81*v+4).subs(v,vmap))-(w*w+28)**2/4)==0
# Quartic Jacobian map; 4300240 = 4*1075060.
Q=1+9*q-2131*q*q-7560*q**3+1075060*q**4
X=(2*(Z+1)+9*q)/q**2;Y=((X*X-4300240)*q-9*X+15120)/2
bc0,bc1,bc2=map(F,(-2131,-4368280,9308044900))
assert s.rem(s.fraction(s.cancel(Y*Y-X**3-bc0*X*X-bc1*X-bc2))[0],Z*Z-Q,Z)==0
base=base_cert(bc0,bc1,bc2,(F(8605,4),F(-16965,8)))
assert base['j']==r['j']
samples=[]
for sample in r['specializations']:
    t,z=map(F,(sample['u'],sample['z']));assert z*z==evalf(D,u,t)
    a,b=evalf(aa,u,t),evalf(bb,u,t)
    P=[]
    for i,sec in enumerate(r['sections']):
        x,y=evalf(sec['x'],u,t),evalf(sec['y'],u,t)*(z if i==2 else 1)
        P.append((x,y))
    T=tuple(evalf(x,u,t) for x in r['torsion_T'])
    cert=rank_sample(a,b,P,T)
    samples.append(dict(u=str(t),v=str(evalf(V,u,t)),sample_j=str(j(a,b,F(0))),cert=cert))
br=(81*v*v-81*v+4)*(9+28*v-28*v*v)
assert all(f.degree()==2 and m==1 for f,m in s.Poly(br,v).factor_list()[1])
out.append(dict(name='C',branch=str(primitive(br)),key=branch_key(br),base=base,samples=samples))
# The x(T)/x(2T) ratio is invariant under Q-isomorphism fixing the unique rational
# nonzero point of order two at (0,0); the other order-eight generator up to
# sign is T+4T, with x=B/x(T). Check that it inverts this ratio.
XT=-4*v**3*(v-1);YT=4*v**3*(v-1)*(2*v-1);X2=4*v*v*(v-1)**2
assert s.cancel(YT**2-E(A,B,XT))==0
assert s.cancel(((3*XT**2+2*A*XT+B)/(2*YT))**2-A-2*XT-X2)==0
assert s.cancel(XT/X2-v/(1-v))==0
assert s.cancel(B/XT/X2-(1-v)/v)==0
# Compare exact branch keys up to diamond reflection, and all parameter j-invariants.
keys=[branch_key(P) for P in oldpolys]+[x['key'] for x in out]
assert len(set(keys))==6
assert len(set(oldjs+[x['base']['j'] for x in out]))==6
# Pairwise determine minimum union branch count under reflection (both polynomials squarefree degree4).
P=oldpolys+[s.sympify(x['branch']) for x in out]
unions={}
for i,jj in combinations(range(6),2):
    mn=min(8-s.degree(s.gcd(P[i],P[jj].subs(v,1-v) if refl else P[jj]),v) for refl in (False,True))
    assert mn>=5;unions[str((i,jj))]=int(mn)
outdata=dict(old_base_j=oldjs,old_branch_keys=keys[:3],families=out,union_branch_min=unions)
assert json.loads(json.dumps(outdata)) == json.load(open('data/comparison-receipt.json'))
print('C sample determinants',[x['cert']['det'] for x in samples],'base j',base['j'])
print('SIX DISTINCT BASE j and branch fingerprints; pairwise union >=5; newer 2026 sources not checked')
