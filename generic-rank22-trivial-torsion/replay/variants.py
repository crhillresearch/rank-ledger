from exact import *
def parameters(N=6):
 T=RF([0,1]);v=(T*T-1)/(2*T);P=v-1;q=P/(P+1);lam=2*P*q
 A=-1-lam;B=lam
 def add(U,V):
  x,y=U;a,b=V
  if x==a:
   if y==-b:return None
   s=(3*x*x+2*A*x+B)/(2*y)
  else:s=(b-y)/(a-x)
  z=s*s-A-x-a
  return z,s*(x-z)-y
 M=(q*q,q*q*(2*P+1)/(P+1));seq={1:M}
 for n in range(2,N+1):seq[n]=add(seq[n-1],M)
 hs={}
 for n,U in seq.items():
  if n==1:continue
  for sg in (1,-1):
   i=q+(sg*U[1]+M[1])/(U[0]-M[0])
   h=2*(P-i)/(i*i-1)
   hs[sg*n]=h
 return P,q,hs
def sext_n(P,q,h,k):
 s,R,t=(1+h*k)/(k-h),(h+k)/(k-h),(h*k-1)/(k-h)
 D=[s+t,s-t]
 for u in (P,q):
  a=s+R*u;d=(a*a+1-u*u).sqrt();D.extend([a+d,a-d])
 assert all((1+a*b).sqrt()**2==1+a*b for a,b in combinations(D,2))
 return D
def regular(ret):
 e=[RF(1)]+[RF(0)]*len(ret)
 for a in ret:
  for i in range(len(ret),0,-1):e[i]+=a*e[i-1]
 return e[4]==(e[1]-(e[5] if len(ret)==5 else 0))**2/4-e[2]-1
