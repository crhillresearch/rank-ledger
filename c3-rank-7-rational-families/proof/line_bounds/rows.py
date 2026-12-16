import sympy as S,numpy as np,json,sys

def ev(f,p):
 x=np.arange(p,dtype=np.int64);y=np.zeros(p,dtype=np.int64)
 for c in f:y=(y*x+c%p)%p
 return y
for c in map(int,sys.argv[1:]):
 d=json.load(open('support_%s.json'%c));fs=json.load(open('factors_%s.json'%c));n=len(fs);base={};records=[]
 for p in S.primerange(7,3000):
  if p%3!=1:continue
  h=ev(d['h'],p);der=ev([v*(len(d['h'])-1-i) for i,v in enumerate(d['h'][:-1])],p);a=ev(d['a'],p);b=ev(d['b'],p)
  ts=np.flatnonzero((h==0)&(der!=0)&(a!=0)&(b!=0))
  if not len(ts):continue
  z=next(i for i in range(2,p) if pow(i,3,p)==1);cl={1:0,z:1,z*z%p:2};vals=[ev(f,p) for f in fs]
  for t in ts:
   v=[int(f[t]) for f in vals]
   if not all(v):continue
   row=[cl[pow(x,(p-1)//3,p)] for x in v];w=row[:]
   for j in range(n):
    if not w[j]:continue
    if j in base:w=[(a-w[j]*b)%3 for a,b in zip(w,base[j])]
    else:base[j]=[x*pow(w[j],-1,3)%3 for x in w];records.append([p,int(t),row]);print('ROW',c,p,int(t),len(base),flush=True);break
  if n-len(base)<=8:break
 print('FIRST',c,n,len(base),n-len(base),flush=True)
 print('DUAL',c,'p13 m0',ev(d['a'],13)[0],ev(d['b'],13)[0], 'f0', fs[0],flush=True)
 assert n-len(base)==8
 open('rows_%s.json'%c,'w').write(json.dumps(records))
