from exact import RF, combinations

def make_points(D,p,q,s,R,t):
 e=[RF(1)]+[RF(0)]*6
 for a in D:
  for i in range(6,0,-1):e[i]+=a*e[i-1]
 S=e[1]/2;z=(e[2]-S*S)/2;J=e[3]-2*S*z;V=e[4]-z*z;W=e[5]+J;kap=S*S-4*(1+z)
 def CV(x):return (S*(x+V)-2*(1+z)*J-2*W)**2+(x-kap)*((x+V)**2+4*e[6]*x-4*J*W)
 xs=[kap]
 for x,y in combinations(D,2):xs.append(((x+y)**2-S*(x+y)-x*y+z)**2/(1+x*y))
 for I in [(2,3),(4,5),(0,),(1,)]:
  aa=D[I[0]]
  if len(I)==1: pp,rr,w=aa,RF(1),aa+e[6]/aa
  else:
   bb=D[I[1]];pp=aa+bb;rr=(1+aa*bb).sqrt()
   w=pp+(pp+rr*(aa-bb))*(pp*pp-2*S*pp+4*(1+z))/(pp*pp-4*rr*rr)
  mm=2*rr-pp;L=2*(S*rr-1-z-rr*rr)
  xs.append((rr*rr*J+W-w*L/2+mm*(w*w/4-e[6]))/rr-V)
 dd,ll=p*q,p+q;G=s*s-(dd+1)**2*R*R
 U=(dd**4+2*dd**3-12*dd*dd-18*dd+11)/2
 U+=(dd**3+2*dd*dd-4*dd-7)*s*s-(dd**4+2*dd**3-4*dd*dd-6*dd+5)*R*R
 U-=(dd**3+2*dd*dd+3*dd+4)*ll*s*R
 U-=G*((2*dd+1)*s*s+2*dd*ll*s*R+(dd*dd-1)*R*R)/2
 Z=ll*s*(G-dd*dd-2*dd+1)+dd*R*((dd+3)*G+dd**3+5*dd*dd+5*dd-1)
 xs.extend([(U+t*Z)/(dd+2)-V,(U-t*Z)/(dd+2)-V])
 pts=[]
 for x in xs:
  c=CV(x);y=c.sqrt();assert y*y==c;pts.append((x,y))
 return pts,CV
