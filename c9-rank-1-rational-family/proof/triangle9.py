"""Cubic pencil with I9 at infinity. Study base multiplicities and node contacts."""
import itertools, math
import sympy as S
x,y,z,w=S.symbols("x y z w")
def parts(d,n):
 for v in itertools.combinations(range(d+n-1),n-1):
  yield tuple(b-a-1 for a,b in zip((-1,)+v,v+(d+n-1,)))
def classes(d,g=0):
 for h in parts(d,9):
  if min(h,h[3:]+h[:3],h[6:]+h[:6])!=h:continue
  a=[h[i]-h[i+2] for i in range(0,9,3)]
  v=[4*a[i]-2*a[(i+1)%3]+a[(i+2)%3] for i in range(3)]
  U=[[m,m-9*h[3*i],m-9*(h[3*i]+h[3*i+1])] for i,m in enumerate(v)]
  n,r=divmod(81*(d-2+2*g)+sum(a*a for L in U for a in L),54*d)
  if r or any((3*n+a)%9 or (3*n+a)<0 for L in U for a in L):continue
  M=[[ (3*n+a)//9 for a in L] for L in U]
  assert 3*n-sum(map(sum,M))==d and n*n-sum(a*a for L in M for a in L)==d-2+2*g
  yield n,M
def mons(n,M):
 exp=[]
 for u in parts(n,3):
  if all(u[(i+1)%3]+u[(i+2)%3]>=a and u[(i+1)%3]+2*u[(i+2)%3]>=a+b for i,(a,b,c) in enumerate(M)):exp.append(u)
 rows=[]
 for i,(a,b,c) in enumerate(M):
  for r in range(a+b,a+b+c):
   for k in range(a+b+c-r):
    row=[]
    for u in exp:
     e,f=u[(i+1)%3],u[(i+2)%3]
     row.append(math.comb(f,k)*(-1)**(f-k) if f>=k and e+2*f==r else 0)
    rows.append(row)
 return exp,rows
def forms(n,M):
 exp,rows=mons(n,M)
 A=S.Matrix(rows) if rows else S.zeros(0,len(exp))
 return [sum(c*x**i*y**j*z**k for c,(i,j,k) in zip(b,exp)) for b in A.nullspace()]
def re(a):
 return S.rem(a,w*w+w+1,w).expand()
def node(A,j):
 def data(f):
  p={x:w*w,y:w,z:1}
  return [re(v.subs(p)).coeff(w,k) for v in [f,f.diff(y)-w**j*f.diff(x)] for k in [0,1]]
 M=S.Matrix([data(f) for f in A]).T
 for sol in M.nullspace():yield S.factor(sum(a*b for a,b in zip(sol,A)))
if __name__=='__main__':
 L=list(classes(4));print(len(L))
 for n,M in L:
  A=forms(n,M);assert len(A)==4
  for j in [0,2]:
   for sol in node(A,j):print(n,M,j,sol)
