"""Finite majorants for a transverse disk construction.
Decimal calculations use directed rounding.
"""
from decimal import Decimal as N, getcontext, ROUND_CEILING
from math import comb
getcontext().prec = 80
getcontext().rounding = ROUND_CEILING
Z = N(0)
O = N(1)

def lower(a, b):
    return -(-N(a)/b)

def down(a, b):
    return -(-N(a)*b)

def sqlo(x):
    return x.sqrt().next_minus()

def sqhi(x):
    return x.sqrt().next_plus()

class Pair:
    """Bounds on even mass, odd mass, constant and weighted odd mass."""
    __slots__ = ('x','y','m','w')
    def __init__(self,x,y=Z,m=None,w=None):
        self.x=N(x)
        self.y=N(y)
        self.m=N(m) if m is not None else self.x
        self.w=N(w) if w is not None else self.y
    def __add__(self,p):
        if isinstance(p,Pair):
            return Pair(self.x+p.x,self.y+p.y,self.m+p.m,self.w+p.w)
        return Pair(self.x+p,self.y,self.m+p,self.w)
    __radd__=__add__
    def __mul__(self,p):
        if not isinstance(p,Pair):
            return Pair(self.x*p,self.y*p,self.m*p,self.w*p)
        def wt(a,b):
            return N('.55')*a.x*b.y+a.m*max(b.w-down(N('.55'),b.y),0)
        return Pair(self.x*p.x+self.y*p.y,self.x*p.y+self.y*p.x,None,wt(self,p)+wt(p,self))
    __rmul__=__mul__
    def __truediv__(self,p):
        return self*(O/p)
    def inv(self):
        assert self.x+self.y<1
        d = -((self.y*self.y)-down(-(self.x-1),-(self.x-1)))
        assert d>0
        return Pair(1-self.x,self.y)/d
    def __repr__(self):
        return f'({self.x:.5f},{self.y:.5f})'
    def total(self):
        return self.x+self.y

def mass(p0,p1):
    """Upper bounds on the perturbing mass, length scale and frequency."""
    a0,a1=1-p1,1-p0
    b0,b1=1+p0+p0*p0,1+p1+p1*p1
    c0,c1=1+a0+a0*a0,1+a1+a1*a1
    assert p0.as_tuple().exponent >= -13 and p1.as_tuple().exponent>=-13
    m = a1*a1*a1*b0/(a1*a1*a1*b0+p0*p0*p0*c1)
    R = 2+p0*p0*p0+lower(a0*a0*(2+a0)*b0,c1)
    R = R.next_minus()
    s = p1/R
    e = sqhi((p1*p1*p1 + a1*a1*a1*b1/c0)/down(down(R,R),R))
    return m,min(s,O/3),min(e,N('.192451'))

def kepler(e):
    x,y=N('.86'),O
    for _ in range(19):
        r=(x+y)/2
        if -(-r*r-down(down(down(down(2,e),r),r),r)) > 1:
            y=r
        else:
            x=r
    x-=N("1e-19")
    assert x*x+2*e*x*x*x<1
    return x,y

def fixed(p0,p1,e0,e1):
    """Find and certify invariant Fourier bounds on a parameter box."""
    m,s,ec=mass(p0,p1)
    if ec<e0:
        return ()
    e=min(e1,ec)
    q0=kepler(e)[0]
    q1=kepler(e0)[1]
    T0=down(q0,q0)
    T=q1*q1
    j=(1-T0)/2
    j0=max(Z,lower(-(T-1),2))
    a=(1+j)/q0
    a0=lower((1+j0).next_minus(),q1)
    D=(1-j0)/(1+j0).next_minus()
    D0=lower(-(j-1),1+j)
    L=O/(1-j*j).next_minus()
    omega_inv=O/(1+j0).next_minus()
    omega=omega_inv*omega_inv
    B=4*e*a-down(6*e0*e0,T0)
    rho0=max(Z,-(6*e*e*T-down(4*e0,a0)))
    rho0=lower(down(down(rho0,T0),T0),2)
    rho0=max(Z,rho0.next_minus())
    gam=(1+j)*(1+j)/down(down((2+j0).next_minus(),q0),T0)
    assert 0<=j0<=j<=N(".14") and 0<a0 and rho0<1
    inv2=O/(4-omega).next_minus()
    def solve(F,H):
        return (Pair(e*(2*F.x+L*H.x)*inv2,gam*(F.w+L*H.w),0),
                Pair(e*(F.x+2*H.x*inv2),gam*(D*F.w+H.w)))
    Fi=Pair(0)
    Hi=Pair(0)
    Ui=Pair(0)
    Vi=Pair(0)
    for n in range(2,7):
        amp=m/a0*T*T
        for _ in range(n-2):
            amp*=s*T
        for ix in range(n%2,n+1,2):
            i=(n+ix)//2
            P=comb(2*i,i)*comb(2*n-2*i,n-i)*(1+(ix!=0))
            fn=amp*P*(n+1-rho0)/(4**n)
            hn=amp*P*ix/(4**n)
            c3=Pair(1,0,int(ix==0)) if n%2==0 else Pair(0,1)
            Fi+=fn*c3
            Hi+=hn*c3
            if ix==0:
                vn=e*fn
                un=0
            else:
                f=gam if ix==1 else e/(ix*ix-omega).next_minus()
                un=f*(ix*fn+L*hn)
                vn=f*(D*fn+ix*hn)
            Ui+=un*c3
            Vi+=vn*c3
    z=s*T
    assert z<N('.4')
    tail=m*T*T/a0*z*z*z*z*z/(1-z).next_minus()*(8+z/(1-z).next_minus())
    C=Pair(tail,tail)
    Fi+=C
    Hi+=C
    u,v=solve(C,C)
    Ui+=u
    Vi+=v
    M=Pair(0,s)
    W0=T*T*Pair(1,0,N('.25'))+T*T*T*M*(T*M).inv()
    def step(U,V,d):
        t=T+e*d
        J=(t*M).inv()
        J0=(T*M).inv()
        W=t*t*J
        W=Pair(W.x,W.y)
        dc=M*J*J0*d
        dw=M*((t*t+T*t+T*T)*d*J+T*T*T*dc)
        aux=M*T*T*T*J0*dc
        Gt=(3+J)*dw+aux
        Ht=(2+J)*dw+aux
        # The series of degree at least three needs only the two parity sums.
        dw=Pair(dw.x,dw.y)
        Gt=Pair(Gt.x,Gt.y)
        Ht=Pair(Ht.x,Ht.y)
        lead=2*T*d
        d2=Pair((d*d).x,(d*d).y)
        dW=dw+Pair(1,0,N('.25'))*lead+e*d2
        dG=Gt+Pair(3,0,N('.75'))*lead+3*e*d2
        dH=Ht+Pair('1.5',0,0)*lead+N('1.5')*e*d2
        R=L*(e*e*(3*T+e*d)*d*d/2+m*e*T*(d*W+T*dW)+T*a*d*V+T*t*(U*U+V*V)/2)
        nD=L*T*T*(a*V+e*m*W0)+e*R
        nr=R*B+(2*L-1)*V*V+U*U+4*e*d*V+3*e*e*d*d+2*m*e*dG
        nh=2*(1-D0)*V*U+4*e*d*U+2*m*e*dH
        F=(nr/2+e*V*Fi)/a0*(e*V/a0).inv()
        H=(nh/2+e*V*Hi)/a0*(e*V/a0).inv()
        u,v=solve(F,H)
        return Ui+u,Vi+v,nD,F,H
    U,V,d=Ui,Vi,Pair(0)
    for it in range(22):
        if max(U.total(),V.total(),d.total())*e>N('.075'):
            return None
        u,v,x,F,H=step(U,V,d)
        if all(y.x<=z.x and y.y<=z.y and y.m<=z.m for y,z in [(u,U),(v,V),(x,d)]):
            return e0,e,s,m,T0,T,a0,a,d.total()*e,U.total()*e,V.total()*e,(e*e*(Fi+F)+e*L*V).total(),(e*e*(Hi+H)+e*D*U).total()
        def inc(f):
            k=N('1.08') if it%4==2 else O
            return Pair(k*f.x,k*f.y,k*f.m)
        U,V,d=inc(u),inc(v),inc(x)
    return None

def phase(bundle):
    """Strict drift on the inner and outer portions of the energy surface."""
    e0,e,s,m,T0,T,a0,a,d,r,v,rd,vd=bundle
    u0=-(v-a0)
    u=a+v
    A=sqhi(r*r+u*u)
    bcut=N("1.70") if e0<N(".06") else N("1.50")
    S=T+d
    lam=m*e*e
    drift=rd+sqhi(rd*rd+vd*vd)
    for t in (N("1.05"), bcut):
        f=O/(-(s*t-1))
        h=O/(-(s*S-1))
        W=(t+S)*f+S*S*s*f*h
        G=(2+f)*W+S*S*s*f*h*h
        H=(1+f)*W+S*S*s*f*h*h
        if down(4,u0)<3*e*(t+S)+2*m*e*G:
            return "sign"
        K=4*e*r+2*lam*H
        J=4*e*u+2*lam*G
        den=-(t*S*(e*e*(t+S)+2*lam*W)-2)
        if den<=0:
            return "denominator"
        b2=N("1.04")
        C=S/den
        z=4*e*t+drift+C*K*(b2+t*A)
        if t==N("1.05"):
            z+=C*J*(2+2*b2*(A+2*r)+t*(A+2*r)*(A+2*r))/down(8,u0)
        elif u0<=N(".992"):
            return "inner speed"
        if z>=u0:
            return ("inner",t,z,u0)
    kap=N(".65")
    def outer(t0,t):
        b=sqhi(2/t0-1+t0*t0/27)
        g=down(3+t0,sqlo(lower(t0,3*(6+t0))))
        k0=4*e0*t0
        k=4*e*t
        if u0<=kap*r+b*sqhi(1+kap*kap):
            return False
        for speed in [Z,b]:
            for w in (u0,u):
                LHS=(k-w)*speed+r*r+((u-u0)/2)*((u-u0)/2)+2*(r*vd+w*rd)-down(g,-(kap*r-w))
                X=g*speed+w*w-down(w,k0)-down(down(2,speed),rd)
                Y=w*k+2*speed*rd-down(g,speed)-down(w,w)
                F=max(X,Y)
                G=kap*g*speed+k*r+2*speed*vd
                if LHS+sqhi(F*F+G*G)>=0:
                    return False
        return True
    def rec(t0,t,n):
        if outer(t0,t):
            return True
        if n==0:
            return False
        mid=(t0+t)/2
        return rec(t0,mid,n-1) and rec(mid,t,n-1)
    if not rec(bcut,N(3),5):
        return "outer"
    return "OK"

def verify():
    stats=[0,0,0]
    def check(p,q,a,b,d):
        bundle=fixed(p,q,a,b)
        stats[0]+=1
        if bundle==():
            stats[1]+=1
            return
        if bundle is not None and phase(bundle)=="OK":
            stats[2]+=1
            return
        assert d < 20, (p,q,a,b,bundle)
        if 5*(b-a)>q-p:
            mid=(a+b)/2
            check(p,q,a,mid,d+1)
            check(p,q,mid,b,d+1)
        else:
            mid=(p+q)/2
            check(p,mid,a,b,d+1)
            check(mid,q,a,b,d+1)
    check(Z,O,Z,N('.193'),0)
    print('Verified boxes',stats[2], 'outside parameter region',stats[1])

def scalar_signs():
    """Coefficient checks after clearing positive denominators on two rectangles."""
    from math import comb
    from collections import defaultdict

    class Poly(dict):
        def __add__(self, other):
            out = Poly(self)
            for k, c in (other if isinstance(other, Poly) else {(0, 0): other}).items():
                out[k] = out.get(k, 0) + c
            return out

        __radd__ = __add__

        def __mul__(self, other):
            if not isinstance(other, Poly):
                return Poly({k: other * v for k, v in self.items()})
            out = defaultdict(int)
            for (i, j), b in self.items():
                for (s, t), c in other.items():
                    out[i+s, j+t] += b*c
            return Poly(out)

        __rmul__ = __mul__

        def __sub__(self, other):
            return self + (-1)*other

        def __rsub__(self, other):
            return other + (-1)*self

        def __pow__(self, n):
            p = Poly({(0, 0): 1})
            for _ in range(n):
                p = p * self
            return p

    x, r = Poly({(1, 0): 1}), Poly({(0, 1): 1})
    a, u = 1-x, 1-r
    f, j, k = 1+x+x**2, 3-3*x+x**2, 9-10*x+3*x**2+x**4
    mass = a**3*f
    den = mass+x**3*j
    G = 3*(x+r)*den*u**2 + 2*a*f*(u+a-2*a**2*u**2)
    T = 2*x*j*u+den*r*u+2*a*f*r
    angular = 7*G**2-68*mass*(1-u**3)*T
    radial = 3*(6*x*j+r*k)*j**2*G**2-(3*x*j+r*k)**2*k**2*T*u**3

    def count(poly, lower, upper):
        terms = [(i+j, j, v) for (i, j), v in poly.items() if v]
        n = max(i for i, j, v in terms)
        m = max(j for i, j, v in terms)
        out = defaultdict(int)
        for i, j, v in terms:
            for h in range(i+1):
                b = v*2**(n-i)*comb(i,h)*lower**(i-h)*upper**h
                if b:
                    for s in range(n-i+1):
                        for t in range(m-j+1):
                            out[h+s, j+t] += b*comb(n-i,s)*comb(m-j,t)
        values = [v for v in out.values() if v]
        return n, m, len(values), min(values)


    assert count(angular, 0, 1) == (14, 6, 89, 102816)
    assert count(angular, 1, 2) == (14, 6, 93, 102816)
    assert count(radial, 0, 2) == (27, 7, 129, 391378894848)


if __name__ == "__main__":
    scalar_signs()
    print("Verified angular and radial polynomial signs")
    verify()
