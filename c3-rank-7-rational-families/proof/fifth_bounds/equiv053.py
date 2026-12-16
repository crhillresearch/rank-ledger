import json
# Homogeneous substitution via coefficient-vector Horner; ascending coefficient lists.
def lin(f,a,b):
 g=[0]*(len(f)+1)
 for i,v in enumerate(f):g[i]+=b*v;g[i+1]+=a*v
 return g
def transform(f,M):
 a,b,c,d=M;g=[f[0]];z=[1]
 for v in f[1:]:
  g=lin(g,a,b);z=lin(z,c,d)
  for i,w in enumerate(z):g[i]+=v*w
 return g[::-1]
D={k:json.load(open(f'support_{k}.json')) for k in ('01','02','12')}
for k,M in [('02',(-8,19,-3,7)),('12',(-1,5,0,1))]:
 for v in 'abh':
  x=transform(D['01'][v],M);y=D[k][v];assert len(x)==len(y);print(k,v,'equal',x==y,'negative',x==[-z for z in y],flush=True)
  assert x==y
 print('WEIGHTED TATE MODELS EQUAL',k,M,flush=True)
