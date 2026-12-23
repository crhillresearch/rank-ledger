from exact import RF

def coeff(D):
 e=[RF(1)]+[RF(0)]*6
 for a in D:
  for j in range(6,0,-1):e[j]+=a*e[j-1]
 S=e[1]/2;Z=(e[2]-S*S)/2;J=e[3]-2*S*Z;V=e[4]-Z*Z;W=e[5]+J;kap=S*S-4*(1+Z)
 def C(x):return (S*(x+V)-2*(1+Z)*J-2*W)**2+(x-kap)*((x+V)**2+4*e[6]*x-4*J*W)
 c=C(RF(0));a=(C(RF(1))+C(RF(-1))-2*c)/2;b=(C(RF(1))-C(RF(-1))-2)/2
 A=b-a*a/3;B=c-a*b/3+2*a*a*a/27
 j=1728*4*A**3/(4*A**3+27*B**2)
 return j
