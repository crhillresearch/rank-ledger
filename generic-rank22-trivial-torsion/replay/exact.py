from flint import fmpq_poly as Poly, fmpq
from itertools import combinations
from math import prod
import json
class RF:
 def __init__(self,n,d=1):
  if isinstance(n,RF):self.n,self.d=n.n,n.d;return
  n,d=Poly(n),Poly(d)
  if not d:raise ZeroDivisionError
  if not n:self.n,self.d=Poly(0),Poly(1);return
  g=n.gcd(d);n=n//g;d=d//g;a=d.leading_coefficient();self.n=n/a;self.d=d/a
 def __add__(self,b):
  b=RF(b);return RF(self.n*b.d+b.n*self.d,self.d*b.d)
 __radd__=__add__
 def __neg__(self):return RF(-self.n,self.d)
 def __sub__(self,b):return self+-RF(b)
 def __rsub__(self,b):return RF(b)+-self
 def __mul__(self,b):
  b=RF(b);return RF(self.n*b.n,self.d*b.d)
 __rmul__=__mul__
 def __truediv__(self,b):
  b=RF(b);return RF(self.n*b.d,self.d*b.n)
 def __rtruediv__(self,b):return RF(b)/self
 def __pow__(self,n):return RF(self.n**n,self.d**n) if n>=0 else RF(self.d**(-n),self.n**(-n))
 def __eq__(self,b):
  b=RF(b);return self.n==b.n and self.d==b.d
 def sqrt(self):return RF(self.n.sqrt(),self.d.sqrt())
 def __repr__(self):return str(self.n)+' / '+str(self.d)
