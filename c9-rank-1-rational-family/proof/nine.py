"""The rational I9 pencil and a degree-four cover with marked order nine."""
import sympy as S
def a(t):
    return (t**3-3*t**2+1)/(t*(t-1))
def order9(t):
    return -1/(t-1),-1/(t*(t-1))
def lift(z):
    s=(z**3-2*z*z-z+1)/(3*z*(z-1))
    t=-z*(z**3-2*z*z+2*z-2)/(2*z**3-4*z*z+4*z-1)
    return s,t
def degree4(s):
    return -(3*s**4+8*s**3+6*s**2+6*s+1)/(2*s**3+2*s**2+2*s+1)
def point(s):
    X=(2*s**3+2*s**2+2*s+1)/(s*s+1)**2
    Y=-1/(s*s+1)
    return -X,X**2/Y
def eq(a,x,y):
    return y*y+a*x*y+y-x**3
def add(a,P,Q):
    if P is None:return Q
    if Q is None:return P
    x,y=P
    u,v=Q
    if not S.cancel(x-u):
        if not S.cancel(y+v+a*x+1):return None
        m=S.cancel((3*x*x-a*y)/(2*y+a*x+1))
    else:m=S.cancel((v-y)/(u-x))
    h=S.cancel(m*m+a*m-u-x)
    return S.factor(h),S.factor(-(a+m)*h+m*x-y-1)
def verify():
    s,t,z=S.symbols("s t z")
    b=degree4(s)
    n=2*s**3+2*s**2+2*s+1
    assert S.cancel(b*b+3*b+9-(s*s+s+1)**3*(9*s*s+3*s+7)/n**2)==0
    assert not S.cancel(eq(b,*point(s)))
    assert not S.cancel(eq(a(t),*order9(t)))
    T=order9(t)
    U=add(a(t),T,add(a(t),T,T))
    print("3T",U)
    assert U in [(0,0),(0,-1)]
    assert add(a(t),U,add(a(t),U,U)) is None
    S0,T0=lift(z)
    assert not S.cancel(a(T0)-degree4(S0))
    for i in range(3):
        assert S.cancel(point(S0)[0]-order9(T0)[0])
        T0=S.factor(1/(1-T0))
    assert S.cancel(point(S0)[0])
    print("Verified the lift and distinct x from all nonzero 9-torsion")
    print("a at z=2",a(lift(S.Integer(2))[1]))
if __name__=="__main__":verify()
