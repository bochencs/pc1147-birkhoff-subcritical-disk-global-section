"""Independent rational certificate for PC-1147. Standard library only.
Run python3 -I -B audit_ref_check.py [--leaves]. No input files.
All order decisions are exact. Fractions for mass bounds are rounded up
on a binary grid to limit denominator growth. Floats only format output.
"""
from fractions import Fraction as R
from math import isqrt, factorial
from hashlib import sha256
from sys import argv

if not __debug__:
    raise RuntimeError("Run with assertions enabled")

GRID = 1 << 112
def up(x):
    return R(-((-x.numerator * GRID) // x.denominator), GRID)

def root(x, high=True):
    n = isqrt(x.numerator * GRID**2 // x.denominator)
    assert R(n*n, GRID**2) <= x < R((n+1)**2, GRID**2)
    return R(n + int(high), GRID)

def coefficients(samples):
    """Newton forward differences to ordinary powers on 0,...,n."""
    row, basis = list(samples), [1]
    terms = [0]*len(row)
    for k in range(len(row)):
        weight, rem = divmod(row[0], factorial(k))
        assert rem == 0
        for i, c in enumerate(basis):
            terms[i] += weight*c
        basis = [a-k*b for a,b in zip([0]+basis, basis+[0])]
        row = [b-a for a,b in zip(row, row[1:])]
    return terms

def tensor(values):
    return list(zip(*(coefficients(col) for col in zip(*map(coefficients, values)))))

def evaluate(x,r,which):
    # Evaluate the two cleared differences directly, not by coefficient sums.
    a, u = 1-x, 1-r
    j = 1+a+a*a
    f = 1+x+x*x
    p = a**3*f
    d = p+x**3*j
    k = 2*j + d + 2*a*a*f  # 2d C/x^2
    assert k == 9-10*x+3*x*x+x**4
    U = 3*d*u*u*(x+r)+2*a*f*(u+a-2*(a*u)**2)
    V = (2*x*j+d*r)*u+2*a*f*r
    if which == 'P':
        return 7*U*U-68*p*(1-u**3)*V
    return 3*j*j*(6*x*j+r*k)*U**2 - (k*(3*x*j+r*k))**2*V*u**3

def appendix():
    # Uncancelled degrees <= 28 in total, <= 7 in r by products above.
    # Reconstruct in both variables, then interpolate the homogeneous
    # substitution independently. No symbolic polynomial package needed.
    for name, patches in [('P',[(0,1,89,102816),(1,2,93,102816)]),
                          ('Q',[(0,2,129,391378894848)])]:
        arr = tensor([[evaluate(x,r,name) for r in range(8)] for x in range(29)])
        supp = [(i,j) for i,line in enumerate(arr) for j,c in enumerate(line) if c]
        n = max(i+j for i,j in supp)
        b = max(j for i,j in supp)
        assert (n,b) == ((14,6) if name=='P' else (27,7))
        for l,h,num,small in patches:
            def val(z,w):
                x = R(l+h*z,2*(1+z))
                result = evaluate(x,x*w/(1+w),name)*(2+2*z)**n*(1+w)**b
                assert result.denominator == 1
                return result.numerator
            matrix = tensor([[val(z,w) for w in range(b+1)] for z in range(n+1)])
            nz = [v for line in matrix for v in line if v]
            assert (len(nz),min(nz)) == (num,small)
            print(name,l,h,'degrees',n,b,'nonzero',len(nz),'minimum',min(nz))

def base_checks():
    # Global constants used in the proof, checked before any branching.
    eps, s, jm = R(3,40), R(1,3), R(7,50)
    gcap = R(192451,10**6)
    assert 27*gcap**2 > 1 and gcap < R(193,1000)
    assert R(86,100)**2 + 2*gcap*R(86,100)**3 < 1
    assert (1+jm)/R(86,100) < R(133,100)
    z = 1+eps
    assert z*z/(1-s*z) < 2 and z*(2-s*z)/(1-s*z)**2 < 5
    lip = ((6*eps+3*eps**2)/54+(2+5*z)/54+R(133,100)*eps+eps**2)/(1-jm**2)
    assert lip < R(1,3)
    ratio = 3*((1+jm)**2-1)/(9*(1+jm)**2-1)
    assert ratio < R(1,10)
    assert R(7,17) < R(13,20)**2
    l = R(21,20)
    assert 2/l-1+l*l/27 < R(992,1000)**2
    assert 1+R(6,5)**4/27 < R(26,25)**2
    assert 2-2*R(6,5)+4*R(6,5)**3/27 < 0 and 12*R(17,10)**2 < 54
    print('radial contraction <=',float(lip),'odd n>=3 relative factor <=',float(ratio))

# Spectrum records are four nonnegative rational upper bounds.
# Vector operations deliberately distinguish scalar multiplication from
# convolution, since scalar multiplication preserves the DC information.
def vec(x=0,y=0,c=None,w=None):
    return tuple(map(up,(x,y,x if c is None else c,y if w is None else w)))

def add(*args):
    return tuple(map(sum,zip(*args)))

def scale(a,v):
    assert a >= 0
    return tuple(up(a*x) for x in v)

def prod(a,b):
    x,y,c,w = a
    X,Y,C,W = b
    # Multiply the weighted odd bound by 20, maximize over constant
    # mass in [0,c] or [0,C] independently, then divide by 20.
    peak = 11*(x*Y+X*y) + c*max(0,20*W-11*Y) + C*max(0,20*w-11*y)
    return vec(x*X+y*Y,x*Y+X*y,w=R(peak,20))

def coarse(a):
    return vec(*a[:2])

def resolvent(a):
    x,y = a[:2]
    assert x+y < 1
    total = 1/(1-x-y)
    alt = 1/(1-x+y)
    return vec((total+alt)/2,(total-alt)/2)

def size(v):
    return v[0]+v[1]

def point(p):
    def poly(t): return 1+t+t*t
    return 1-p,poly(p),poly(1-p)

def envelope(p,q):
    u,f,j = point(p)
    v,F,J = point(q)
    perturb = u**3*f/(u**3*f+p**3*j)
    rmin = 2+p**3+v**2*(2+v)*f/j
    c2 = (q**3+u**3*F/J)/rmin**3
    return up(perturb), up(min(R(1,3),q/rmin)), c2

def orbit_bracket(e):
    # Integer search for the last grid point with nonpositive polynomial.
    n = 2**19
    def at(i): return R(43*n+7*i,50*n)
    def sign(t): return t*t*(1+2*e*t)-1
    i = 0
    for bit in range(18,-1,-1):
        test = i+(1<<bit)
        if sign(at(test))<=0:
            i = test
    a,b = at(i)-R(1,10**19),at(i+1)
    assert sign(a)<0<=sign(b)
    return a,b

def legendre():
    # Real cosine coefficients by Bonnet recurrence, including cos(0).
    prev,now = [R(1)], [R(0),R(1)]
    for n in range(2,7):
        nxt = [R(0)]*(n+1)
        for k,c in enumerate(now):
            for j in (abs(k-1), k+1):
                nxt[j] += c*R(2*n-1,2*n)
        for k,c in enumerate(prev):
            nxt[k] -= c*R(n-1,n)
        assert sum(nxt)==1 and min(nxt)>=0
        for k,c in enumerate(nxt):
            if c:
                assert k%2==n%2
                yield n,k,c
        prev,now = now,nxt
MODES = list(legendre())

def graph(m,s,e0,e):
    low = orbit_bracket(e)[0]
    high = orbit_bracket(e0)[1]
    t,T = low**2,high**2
    j,J = (1-T)/2,(1-t)/2
    assert 0 <= j <= J <= R(7,50)
    a,A = (1+j)/high, (1+J)/low
    D,dmin = (1-j)/(1+j),(1-J)/(1+J)
    L = 1/(1-J**2)
    freq2 = 1/(1+j)**2
    B = 4*e*A-6*e0**2*t
    rho = max(0,4*e0*a-6*e**2*T)*t*t/2
    gamma = (1+J)**2/((2+j)*low**3)
    assert 0<=rho<1 and B>0 and a>0 and gamma>=R(1,2)
    # Check the cancelled formula for mode one at both enclosure ends,
    # including the limiting j=0 case without dividing by zero.
    for q in (low,high):
        h = (1-q*q)/2
        assert (1-1/(1+h)**2)*(1+h)**2/((2+h)*q**3)==h/q**3
        assert (1-h)/(1+h)+(2*h-h*h)/(1-h*h)==1/(1-h*h)
    def inverse(f,h):
        x = e/(4-freq2)
        return (vec(x*(2*f[0]+L*h[0]),gamma*(f[3]+L*h[3]),0),
                vec(e*f[0]+2*x*h[0],gamma*(D*f[3]+h[3])))
    z = s*T
    assert z < R(2,5)
    tail = m*T*T/a*z**5*(8-7*z)/(1-z)**2
    f0 = h0 = vec(tail,tail)
    u0,v0 = inverse(f0,h0)
    def inject(index,amount):
        if index%2: return vec(0,amount)
        return vec(amount,0,amount if not index else 0)
    for n,k,c in MODES:
        amp = m*T*T/a*z**(n-2)*c
        f,h = amp*(n+1-rho), amp*k
        f0,h0 = add(f0,inject(k,f)),add(h0,inject(k,h))
        if k:
            mult = gamma if k==1 else e/(k*k-freq2)
            du,dv = mult*(k*f+L*h),mult*(D*f+k*h)
        else:
            du,dv = 0,e*f
        u0,v0 = add(u0,inject(k,du)),add(v0,inject(k,dv))
    swap = vec(0,s)
    inv0 = resolvent(scale(T,swap))
    quad = vec(1,0,R(1,4))
    w0 = add(scale(T*T,quad),coarse(scale(T**3,prod(swap,inv0))))
    U,V,d = u0,v0,vec()
    for step in range(1,23):
        slack = R(3,40)-e*max(map(size,(d,U,V)))
        if slack<0: return
        S = add(vec(T),scale(e,d))
        inv = resolvent(prod(swap,S))
        S2 = prod(S,S)
        W = coarse(prod(S2,inv))
        # Factored generating functions, with odd moments discarded
        # on all formal tails before using them as Fourier majorants.
        diff = prod(prod(swap,d),prod(inv,inv0))
        cubic = prod(add(S2,scale(T,S),vec(T*T)),prod(d,inv))
        tailW = prod(swap,add(cubic,scale(T**3,diff)))
        aux = scale(T**3,prod(prod(swap,inv0),diff))
        lin = scale(2*T,d)
        sq = scale(e,coarse(prod(d,d)))
        dw = add(coarse(tailW),prod(quad,lin),sq)
        def delta(k,p2,mass):
            rest = add(scale(k,tailW),prod(inv,tailW),aux)
            return add(coarse(rest),prod(p2,lin),scale(mass,sq))
        dg = delta(3,scale(3,quad),3)
        dh = delta(2,vec(R(3,2),0,0),R(3,2))
        u2,v2,d2 = (prod(r,r) for r in (U,V,d))
        dv = prod(d,V)
        rem = scale(L,add(scale(e*e/2,prod(add(vec(3*T),scale(e,d)),d2)),
                          scale(m*e*T,add(prod(d,W),scale(T,dw))),
                          scale(T*A,dv),scale(T/2,prod(S,add(u2,v2)))))
        nd = add(scale(L*T*T,add(scale(A,V),scale(m*e,w0))),scale(e,rem))
        denom = scale(1/(2*a),resolvent(scale(e/a,V)))
        F = prod(denom,add(scale(B,rem),scale(2*L-1,v2),u2,scale(4*e,dv),
                           scale(3*e*e,d2),scale(2*m*e,dg),scale(2*e,prod(V,f0))))
        H = prod(denom,add(scale(2*(1-dmin),prod(V,U)),scale(4*e,prod(d,U)),
                           scale(2*m*e,dh),scale(2*e,prod(V,h0))))
        du,dv = inverse(F,H)
        new = (add(u0,du),add(v0,dv),nd)
        gaps = [old[i]-nxt[i] for old,nxt in zip((U,V,d),new) for i in range(3)]
        if min(gaps)>=0:
            assert all(v[1]==v[3] for v in (U,V,d))
            ds,r,v = (e*size(y) for y in (d,U,V))
            rp = e*L*size(V)+e**2*size(add(f0,F))
            vp = e*D*size(U)+e**2*size(add(h0,H))
            details = {'norm':slack,'odd U':gaps[1],'odd V':gaps[4],
                       'invariance':min(gaps[:2]+gaps[3:]),
                       '1/gamma':1/gamma,'S lower':t-ds}
            assert gaps[2]==0 and details['S lower']>0
            # First vary odd modes only, freezing d and the even modes.
            # Normalize both input changes by the larger of their odd
            # masses. Use Q*Delta F = Delta(QF)
            # - (Delta Q)*F_old, and likewise for H.
            one = vec(0,1)
            diffR = scale(L*T,prod(one,add(scale(A,d),prod(S,add(U,V)))))
            diffF = add(scale(B/2,diffR),
                        prod(one,add(scale(2*L-1,V),U,scale(2*e,d),scale(e,add(f0,F)))))
            diffH = prod(one,add(scale(1-dmin,add(U,V)),scale(2*e,d),scale(e,add(h0,H))))
            dU,dV = inverse(prod(denom,scale(2,diffF)),prod(denom,scale(2,diffH)))
            details['odd gap fixed d'] = 1-max(dU[1],dV[1])
            # Let the radial solution vary as well. Bound its change
            # by absorbing e*R_d' in the two parity components.
            Iprime = prod(swap,prod(inv,inv))
            Wprime = coarse(add(scale(2,prod(S,inv)),prod(S2,Iprime)))
            rdcoef = scale(L,add(scale(3*e**2,add(scale(T,d),scale(e/2,d2))),
                                 scale(m*e*T,add(W,prod(S,Wprime))),
                                 scale(T*A,V),scale(e*T/2,add(u2,v2))))
            dd = prod(resolvent(scale(e,rdcoef)),add(scale(L*T*T*A,one),scale(e,diffR)))
            # Contributions of degree >=3 in the differentiated tails.
            tw = prod(swap,add(scale(3,prod(S2,inv)),prod(prod(S,S2),Iprime)))
            extra = prod(prod(swap,prod(S,S2)),prod(inv,Iprime))
            def high(k):
                return coarse(prod(dd,add(prod(add(vec(k),inv),tw),extra)))
            # Treat degree two separately, dropping all moment savings
            # except on the 2T term.
            dG = add(high(3),scale(6*T,prod(quad,dd)),scale(6*e,coarse(prod(d,dd))))
            dH = add(high(2),scale(2*T,prod(vec(R(3,2),0,0),dd)),scale(3*e,coarse(prod(d,dd))))
            allF = add(diffF,scale(B/2,prod(coarse(rdcoef),dd)),
                       prod(add(scale(2*e,V),scale(3*e*e,d)),dd),scale(m*e,dG))
            allH = add(diffH,scale(2*e,prod(U,dd)),scale(m*e,dH))
            dU,dV = inverse(prod(denom,scale(2,allF)),prod(denom,scale(2,allH)))
            details['odd gap free d'] = 1-max(dU[1],dV[1])
            return step,details,(T+ds,a-v,A+v,r,rp,vp)
        factor = R(27,25) if step in (3,7,11,15,19) else 1
        U,V,d = (scale(factor,vec(*y[:3])) for y in new)

def angles(m,s,e0,e,bounds):
    S,q,Q,r,dr,dv = bounds
    length = root(Q*Q+r*r)
    deriv = dr+root(dr*dr+dv*dv)
    cut = R(17,10) if e0<R(3,50) else R(3,2)
    margins = {'speed':q-R(124,125),'cutoff':q-deriv}
    if min(margins.values())<=0: return
    for l in (R(21,20),cut):
        assert s*max(l,S)<1
        f,h = 1/(1-s*l),1/(1-s*S)
        # Closed forms for the divided differences. The last term
        # differentiates the extra geometric factor in G and H.
        W = (l+S-s*l*S)*f*h
        H = (1+f)*W + S*S*s*f*h*h
        G = H+W
        den = 2-l*S*(e*e*(l+S)+2*m*e*e*W)
        sign = 4*q-e*(3*(l+S)+2*m*G)
        if den<=0 or sign<0: return
        margins['denominator'],margins['J sign'] = den,sign
        tbound = R(26,25)
        expense = (4*e*r+2*m*e*e*H)*(tbound+l*length)
        if l<cut:
            wide = length+2*r
            expense += (4*e*Q+2*m*e*e*G)*(2+wide*(2*tbound+l*wide))/(8*q)
        slack = q-4*e*l-deriv-S*expense/den
        if slack<=0: return
        margins['inner first' if l<cut else 'inner second'] = slack
    kappa = R(13,20)
    penalty = (Q-q)**2/4
    def panel(l,h):
        vmax = root(2/l-1+l**2/27)
        Z = root(l*(3+l)**2/(3*(6+l)),False)
        lo,hi = 4*e0*l,4*e*h
        gap = q-kappa*r-vmax*root(1+kappa**2)
        if gap<=0: return
        tests = []
        for v in (0,vmax):
            for w in (q,Q):
                const = (hi-w)*v+r*r+2*(r*dv+w*dr)-Z*(w-kappa*r)
                horiz = max(abs((Z-2*dr)*v+w*(w-k)) for k in (lo,hi))
                vert = (kappa*Z+2*dv)*v+hi*r
                norm2 = horiz*horiz+vert*vert
                budget = -const-penalty
                if budget<=0 or budget*budget<=norm2: return
                tests.append((budget-root(norm2),l,h,v,w,penalty))
        return gap,min(tests)
    panels = []
    stack = [(cut,R(3),0)]
    while stack:
        l,h,depth = stack.pop()
        result = panel(l,h)
        if result:
            panels.append(result)
        elif depth==5: return
        else:
            mid = (l+h)/2
            stack.extend([(l,mid,depth+1),(mid,h,depth+1)])
    margins['g coefficient'] = min(x for x,_ in panels)
    worst = min(y for _,y in panels)
    margins['outer'] = worst[0]
    assert all(x>0 for x in margins.values())
    return len(panels),margins,worst[1:],penalty,length

def angular_lower_bound():
    # Independent sufficient cutoff on 0 < t <= t0 with |t chi_t| <= 1.
    t0 = R(1,10**6)
    alpha = R(107,1000)
    assert 2*R(3,40)**2 < alpha**2
    f = 1/(1-t0/3)
    w = t0**2*f
    assert 2/t0-1-2*w/54 > 1000**2
    assert 1+3*t0**2/27+2*(2+f)*w/54 < 2 and 2*(1+f)*w/54 < 1
    k = 4*R(193,1000)*t0
    b = R(1000)
    err = k+(2*(k+2)+3+2*2*2)/b+6/b**2+2*(1+2/b)*alpha
    assert (R(94,100)-err)/(1+2/b)**2 > R(69,100)
    assert 2*alpha/b < R(1,2)
    # In outer panels N <= -eps*b - lambda*(g-Z*b), Z<=2,
    # |u-A|<=3. Thus -arg' exceeds 6e-6*(1-C/c).
    eps,lam = R(11,100000),R(31,100)
    assert R(4,3)-1+R(9,4)/27 < 1
    assert min(eps/2,lam)/9 > R(6,10**6)
    print("Angular floor 0.000006*(1-C/c), collision neighborhood > 0.69")

def audit():
    start = (R(0),R(1),R(0),R(193,1000))
    todo = [(start,0)]
    records,accepted,rejected = [],[],[]
    minima = {}
    def track(label,x,where):
        if label not in minima or x<minima[label][0]:
            minima[label] = x,where
    largest_cost = maxradius = maxdepth = 0
    while todo:
        box,level = todo.pop()
        p,q,a,b = box
        assert p<q and a<b
        maxdepth = max(level,maxdepth)
        m,s,c2 = envelope(p,q)
        cap = R(192451,10**6)
        if a*a>c2 or a>cap:
            # Re-prove each exclusion by cross-multiplication, without
            # any root enclosure. The universal cap is separately valid.
            L = 2+p**3 + (1-q)**2*(3-q)*(1+p+p*p)/(3-3*p+p*p)
            N = q**3+(1-p)**3*(1+q+q*q)/(3-3*q+q*q)
            assert a*a*L**3>N or 27*a*a>1
            margin = a-min(cap,root(c2))
            assert margin>0
            track('excluded gap',margin,box)
            rejected.append(box)
            row = ('X',0,0)
        else:
            e = min(b,cap,root(c2))
            assert a<=e<=b
            sol = graph(m,s,a,e)
            result = angles(m,s,a,e,sol[-1]) if sol else None
            if not result:
                assert level<20
                axis = 2 if (b-a)*5>q-p else 0
                mid = (box[axis]+box[axis+1])/2
                left,right = list(box),list(box)
                left[axis+1],right[axis] = mid,mid
                todo.extend([(tuple(right),level+1),(tuple(left),level+1)])
                continue
            iterations,saved,params = sol
            count,more,detail,penalty,radius = result
            accepted.append(box)
            row = ('A',iterations,count)
            for key,value in (saved|more).items():
                track(key,value,(box,detail) if key=='outer' else box)
            largest_cost,maxradius = max(largest_cost,penalty),max(maxradius,radius)
        records.append((*box,*row))
    assert len(accepted)==152 and len(rejected)==62
    # Additional closed-rectangle check by slicing at every p-edge and
    # in every intervening open strip. All internal seams are included.
    edges = sorted({x for rec in records for x in rec[:2]})
    assert edges[0]==0 and edges[-1]==1
    for x in edges+[(l+h)/2 for l,h in zip(edges,edges[1:])]:
        intervals = sorted((a,b) for p,q,a,b,*_ in records if p<=x<=q)
        end = R(0)
        for a,b in intervals:
            assert a<=end
            end = max(end,b)
        assert end==start[-1]
    assert sum((q-p)*(b-a) for p,q,a,b,*_ in records)==start[-1]
    canonical = ''.join(' '.join(map(str,rec))+'\n' for rec in records)
    if '--leaves' in argv: print(canonical,end='')
    print('accepted',len(accepted),'excluded',len(rejected),'depth',maxdepth,
          'outer panels',sum(r[-1] for r in records),'max step',max(r[-2] for r in records))
    print('rows SHA256',sha256(canonical.encode('ascii')).hexdigest())
    print('max chord cost',float(largest_cost),'max graph norm bound',float(maxradius))
    for name,(value,where) in minima.items():
        if name=='outer':
            where,detail = where
            print('limiting outer l,h,speed,Q,chord:',*[float(x) for x in detail])
        print(f'{name:16s} {float(value):.12g}',*map(str,where))
    # Give conservative simple lower bounds for the report.
    assert minima['invariance'][0]>0
    assert maxradius < 2
    assert minima['odd gap free d'][0] > R(31,1000)
    assert minima['odd gap fixed d'][0] > R(52,100)
    assert minima['excluded gap'][0] > R(19,10**6)
    assert minima['invariance'][0] > R(28,10**8)
    assert minima['S lower'][0] > R(7,10)
    assert minima['inner first'][0] > R(7,100)
    assert minima['inner second'][0] > R(26,1000)
    assert minima['outer'][0] > R(11,100000)
    assert minima['g coefficient'][0] > R(31,100)
    assert minima['cutoff'][0] > R(94,100)
    angular_lower_bound()
    assert all(x>0 for x,_ in minima.values())
    print('All rational checks passed.')

if __name__=='__main__':
    appendix()
    base_checks()
    audit()
