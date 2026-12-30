#!/usr/bin/env python3
"""Finite algebra checks. Python 3 with SymPy."""
from itertools import product
from random import Random
import sympy as s

def check(b, msg):
    if not b:
        raise AssertionError(msg)

def zero(f, msg):
    check(s.simplify(f) == 0, msg)

def obs(A, B):
    return s.Matrix.vstack(*(B * A**i for i in range(A.rows)))

def branch_tests():
    x, y, z = s.symbols("x y z")
    A = s.Matrix([[0,x,y], [x,0,0], [y,0,z]])
    B = s.Matrix([[1,0,0]])
    H = obs(A, B)
    zero(H.det()-x*y*z, "xyz")
    check((H.subs(z,0) * s.Matrix([0,-y,x])).is_zero_matrix, "dark line")
    for i,j,k in product(range(-2,3), repeat=3):
        m = H.subs({x:i, y:j, z:k})
        check((m.rank()==3) == (i*j*k != 0), "rank at axes")
    M = [obs(s.zeros(2),s.Matrix([r])) for r in [[1,0],[0,1]]]
    check(all(m.rank()==1 for m in M) and s.Matrix.vstack(*M).rank()==2, "mixed test")
    # Check dimension of the full invisible space, including repeated eigenvalues.
    rng = Random(526)
    for trial in range(100):
        n = 1+trial%5
        eigs = [rng.randint(-1,1) for _ in range(n)]
        u = s.Matrix([rng.randint(1,4) for _ in range(n)])
        R = s.eye(n)-2*u*u.T/u.dot(u)
        A = R*s.diag(*eigs)*R.T
        C = s.Matrix(1+trial%3,n,lambda i,j:rng.randint(-1,1))
        if trial%4==0:
            C[:,0] = s.zeros(C.rows,1)
        B = C*R.T
        invisible = 0
        for mu in set(eigs):
            J = [i for i,v in enumerate(eigs) if v==mu]
            invisible += len(J)-C[:,J].rank()
        check(n-obs(A,B).rank()==invisible, "multiplicity")
    # An isolated rank drop and a crossing in the kernel characteristic polynomial.
    X,t,w,h = s.symbols("X t w h")
    A = s.diag(t,-t,2)
    C = s.Matrix([[0,w,1]])
    H = obs(A,C)
    P = (H.T*H+h*(X*s.eye(3)-A)).det().expand().coeff(h,1)
    zero(P-P.coeff(X,1)*(X-t), "generic characteristic")
    check(P.coeff(X,1).coeff(w,2).subs(t,0)!=0, "removable rank drop")
    # Invisible through order r-1, no analytic invisible branch.
    for r in (2,3,7,20):
        det = obs(s.diag(t,1),s.Matrix([[t**r,1]])).det().expand()
        check(det.coeff(t,r)==1 and det.subs(t,0)==0, "late obstruction")
    print("PASS  xyz, 125 lattice points, mixed directions, 100 clusters, crossings and jets")

def graph_tests():
    def cyclic(n,edges):
        A = s.zeros(n)
        for i,j,w in edges:
            v = s.eye(n)[:,i]-s.eye(n)[:,j]
            A += w*v*v.T
        return A.rank()==n-1 and obs(A,s.eye(n)[:1,:]).rank()==n
    for n in range(2,11):
        check(cyclic(n,[(i-1,i,i) for i in range(1,n)]),"rooted path")
    star = [(0,j,1) for j in range(1,5)]
    check(not cyclic(5,star) and cyclic(5,[(0,j,j) for j in range(1,5)]),"weighted star")
    check(cyclic(6,[(0,1,2),(1,2,7),(1,3,11),(2,4,13),(3,4,3),(4,5,5)]),"cycle")
    m,a=s.symbols("m a",positive=True)
    zero((1-1/m)**2+(m-1)/m**2-(1-1/m),"trial flux")
    print("PASS  graph visibility and its symmetric failure, trial flux")

def collar_tests():
    r,ell,lam,n,k=s.symbols("r ell lam n k",positive=True)
    a = ell*s.cosh(r)
    f = s.Function("f")(r)
    u = f/s.sqrt(a)
    op = -s.diff(a*s.diff(u,r),r)/a + (n/a)**2*u
    target = -s.diff(f,r,2)+(s.Rational(1,4)+(n**2/ell**2+s.Rational(1,4))/s.cosh(r)**2)*f
    zero(s.sqrt(a)*op-target,"normalized collar ODE")
    p = s.Function("p")(r)
    F = s.sqrt(p)*f
    err = 3*p.diff(r)**2/(4*p**4)-p.diff(r,2)/(2*p**3)
    zero((F.diff(r)/p).diff(r)/p+(1+err)*F-(f.diff(r,2)+p**2*f)/p**s.Rational(3,2),
         "oscillatory substitution")
    y = s.symbols("y",positive=True)
    zero(s.series((ell*y/s.sin(ell*y))**2,ell,0,4).removeO()-1-ell**2*y**2/3,
         "conformal mass derivative")
    # Both traveling waves share the same phase.
    a,b,c,d,h,j,P,Q,t,R,S = s.symbols("a b c d h j P Q t R S")
    match = lambda x,z,v,w: b*c*x*w-a*d*v*z
    zero(match(h*a*P,h*b*Q,j*c*P,j*d*Q), "common phase")
    check(s.expand(match(h*a*P,h*b*Q,j*c*P**2,j*d*Q))!=0,"different phases")
    zero(match((t-S)*R,(t+S)*R,-(t-S)*R,-(t+S)*R)/2
         +R**2*(t**2-S**2)*(b*c-a*d)/2,"negative witness")
    x,z,v,w=s.symbols("x z v w")
    zero(match(P*x,z/P,P*v,w/P)-match(x,z,v,w),"section independence")
    # Wronskian numerator, with the second pair standing for conjugate data.
    zero((x*(a*v+b*w)-(a*x+b*z)*v)-b*(x*w-z*v),"twist Green identity")
    # For +/- n equal parity cancels, opposite parity doubles the expression.
    for sign in (-1,1):
        for out in (-1,1):
            g=x*w-z*v
            zero(g-((sign*x)*(out*w)-(sign*z)*(out*v))-(1-sign*out)*g,"parity")
    print("PASS  collar ODE, amplitude substitution, conformal coefficient, phase, twist and parity")


def transmission_tests():
    """Rational enclosures. These concern a collar and a radial ODE, not surface spectra."""
    # A Machin enclosure from alternating series, and an enclosure for e.
    from fractions import Fraction as F
    from math import factorial
    def atan_bounds(m):
        term = lambda j: F((-1)**j, (2*j+1)*m**(2*j+1))
        b = sum(term(j) for j in range(8))
        return b, b+term(8)
    L,U = atan_bounds(5)
    l,u = atan_bounds(239)
    pi0,pi1 = F(31415,10000),F(31416,10000)
    check(pi0 < 16*L-4*u < 16*U-4*l < pi1, "pi interval")
    e0 = sum(F(1,factorial(j)) for j in range(15))
    e1 = e0 + F(2,factorial(15))
    # T=32, H=1/4, lambda=5/4 in (23). b=ell*cot(ell*H)<4.
    # Use integer outward rounding of the exponential arguments.
    H,lam = F(1,4),F(5,4)
    length = 32-2*H
    for n,lo,hi,goal in [(1,86,83,F(10)),(2,172,168,F(1,4))]:
        k0,k1 = 2*n*pi0,2*n*pi1
        check(1-(pi1*H/32)**2/6 > F(400,401), "sine bound at the collar section")
        check(k0*k0 > lam*F(401,100)**2, "positive real and cone collar potential")
        m0,m1 = int(k0*length),int(k1*length)+1
        check(1-e0**(-2*m0)-lam/(H*k0)>F(1,7), "collar denominator")
        check(F(1,10**lo)<2*k0*e1**(-m1)<14*k1*e0**(-m0)<F(1,10**hi),
              "real collar transmission")
        # Cone a=1,k=1 in (36), sinh(pi)>10, exp(-x)>=(1-x/1024)^1024.
        check(sum(F(3**j,factorial(j)) for j in range(1,12,2))>10, "sinh lower bound")
        x = (k1**2+lam)*H**2/2
        check(0 < x < 1024 and 10/H*(1-x/1024)**1024 > goal, "cone flux")
        print(f"PASS  n={n} real 1/S in (1e-{lo},1e-{hi}), rotated W > {goal}")
    # Wronskian of the two half-rotated Frobenius series through their leading powers.
    k, A, B, p = s.symbols("k A B p",nonzero=True)
    j=s.I
    # At log radius zero the free asymptotes have data (A,k*B).
    c,h = (p+1/p)/2,(p-1/p)/2
    g0,g1 = j*c*A-h*B, j*c*k*B+h*k*A
    zero(A*g1-k*B*g0-k*h*(A**2+B**2),"half rotation sign")
    # Exact elimination of the incoming direct amplitudes for BOTH orientations.
    q,r,f,d,g=s.symbols("q r f d g")
    for n in (1,2,3,6):
        P=s.Matrix([[0,r**n],[q**n,0]])
        J=s.Matrix([[0,1],[1,0]])
        X=(d*s.eye(2)+g*P)*(s.eye(2)+f*P).inv()
        check((J*X-(J*X).T).applyfunc(s.cancel).is_zero_matrix,"bilinear symmetry")
        Q=P.subs(r,0)
        check((X.subs(r,0)-d*s.eye(2)-(g-d*f)*Q).applyfunc(s.expand).is_zero_matrix,
              "single orientation")
        # Opposite orientations cancel for odd input against even output at alignment.
        w=s.Matrix([1,-1])
        v=s.Matrix([1,1])
        zero((v.T*J*P*w)[0]-(q**n-r**n),"parity control")
        # The complex angular coefficient remains after the diagonal cancels.
        check((v.T*J*Q*w)[0]==q**n,"nonzero orientation")
    print("PASS  half rotation sign, two-sided inverse, aligned cancellation, single orientation")

def cone_tests():
    x,t,v,z,r,a,b,c,d,k,E,M,p=s.symbols("x t v z r a b c d k E M p")
    f=s.Function("f")(v)
    w=(1+t*v)**-2
    K=f.diff(v)**2+(E*w-M)*f**2
    zero(K.diff(v).subs(f.diff(v,2),(M-E*w)*f)+2*t*E*f**2/(1+t*v)**3,
         "tail energy identity")
    zero(t*s.diff(s.Function('A')(t)*w,t) -
         w*(t*s.diff(s.Function('A')(t),t)-2*t*v/(1+t*v)*s.Function('A')(t)),
         "angle derivative forcing")
    h=(s.sqrt(1-t*t*x*x)-1)/t
    zero(s.limit(h/t,t,0)+x*x/2,"bisector displacement")
    n=s.symbols('n',positive=True,integer=True)
    zero(s.integrate(x**2*s.cos(n*s.pi*x),(x,0,1))-2*(-1)**n/(n*s.pi)**2,"mean moment")
    # The corner harmonic projections are nonzero in both bottom types.
    th=s.symbols("th",real=True)
    for poly,angular,expected in [(s.sin(th),s.sin(th),s.pi/4),
                                  (s.sin(th)*s.cos(th),s.sin(2*th),s.pi/8),
                                  (s.cos(th),s.cos(th),s.pi/4),
                                  (s.cos(th)**2,s.cos(2*th),s.pi/8)]:
        zero(s.integrate(poly*angular,(th,0,s.pi/2))-expected,"corner projection")
    # (35) follows by two independent eliminations. Zero off-diagonal is a false control.
    response = z*d+z*z*c*b/(r-z*a)
    P=s.solve(r*p-z*(a*p+b),p)[0]
    zero(z*(c*P+d)-response, "two-port response")
    zero(s.diff(response,z,2).subs(z,0)/2-b*c/r, "second coefficient")
    zero(response.subs({b:0,d:0}),"missing transmission control")
    # S is a pure swap, so the first-order phase statistic always vanishes.
    zero(response.subs({a:0,b:1,c:1,d:0})-z**2/r,"pure swap")
    print("PASS  tail and angle identities, exact mean moment, 4 corner projections, phase elimination")

def elimination_tests():
    X=s.symbols("X")
    rng=Random(5206)
    for j in range(100):
        m=1+j%5
        roots=[rng.randint(-2,2) for _ in range(m)]
        p=s.prod(X-v for v in roots).expand()
        hs=[sum(rng.randint(-2,2)*X**k for k in range(4)) for _ in range(3)]
        if j%2: hs=[h*(X-roots[0]) for h in hs]
        columns=[s.Poly(s.rem(h*X**i,p,X),X) for h in hs for i in range(m)]
        mat=s.Matrix(m,len(columns),lambda i,k: columns[k].nth(i))
        common=any(all(h.subs(X,r)==0 for h in hs) for r in roots)
        check((mat.rank()<m)==common,"same-root test including repetitions")
    # Different rows each admit a root, with no common root.
    p=(X-1)**2*(X+1)**2
    check(s.gcd(s.gcd(p,X-1),X+1)==1,"separate-root control")
    q,r,u,z=s.symbols("q r u z")
    coeff=lambda i,j: (i+1)**2+3*j-4
    F=sum(coeff(i,j)*q**i*r**j for i in range(10) for j in range(10))
    Laurent=s.expand(z**9*F.subs({q:u*z,r:u/z}))
    for n in range(10):
        harmonic=Laurent.coeff(z,9+n)
        zero(harmonic-sum(coeff(n+j,j)*u**(n+2*j) for j in range(10-n)),
             "oriented coefficient and two-step remainder")
    # A flat term can defeat the implication on a single ray.  u is the
    # real transmission scale.  It is not an independent Gevrey coefficient.
    false_model = q*r-u**2
    zero(false_model.subs({q:u*z,r:u/z}), "real locus cancellation")
    check(false_model.subs(r,0)==-u**2,"cannot drop the reverse variable pointwise")
    # Retain the logarithmic length variable before taking the constant coefficient.
    B,Z=s.symbols("B Z")
    # M(0,x) = x + B*x**2, minor h(x)=Z+x.  One small displaced root
    # of M(0,x)-u near zero. The other root is outside the shrinking contour.
    root=s.Integer(0)
    for m in range(1,9):
        residual=s.expand(root+B*root**2-u).coeff(u,m)
        root=s.expand(root-residual*u**m)
    check(all((root+B*root**2-u).expand().coeff(u,m)==0 for m in range(9)),
          "logarithmic contour model")
    check((Z+root).subs(B,0)==Z+u and s.degree(root,B)==7, "log parameter removal")
    print("PASS  100 common-root systems, separate-root control, 10 angular harmonics")
    print("PASS  one-ray false control and degree-eight moving-root expansion")


# Fixed-point complex balls, in units of 2^-400.  A triple (x,y,r) denotes
# all z with |Re(2^400 z)-x|+|Im(2^400 z)-y| <= r.  No floating point.
BITS = 400
UNIT = 1 << BITS
def bc(x,y=0):
    return (x*UNIT,y*UNIT,0)

def badd(a,b):
    return (a[0]+b[0],a[1]+b[1],a[2]+b[2])

def bscale(a,p,q=1):
    check(q>0, "positive scale divisor")
    if q==1:
        return (p*a[0],p*a[1],abs(p)*a[2])
    return (p*a[0]//q,p*a[1]//q,(abs(p)*a[2]+q-1)//q+2)

def bmul(a,b):
    x,y,r=a
    u,v,w=b
    err=(abs(x)+abs(y)+r)*w+(abs(u)+abs(v))*r
    return ((x*u-y*v)>>BITS,(x*v+y*u)>>BITS,((err+UNIT-1)>>BITS)+2)

def binv(a):
    x,y,r=a
    d=x*x+y*y
    s=abs(x)+abs(y)
    check(d>r*s, "inverse separated from zero")
    # The inverse error in units is <= U^2 r s^2 / (d (d-rs)).
    return (UNIT**2*x//d,-(UNIT**2*y)//d,UNIT**2*r*s*s//(d*(d-r*s))+3)

def norm_up(a):
    return abs(a[0])+abs(a[1])+a[2]

def widen(a,err):
    return (a[0],a[1],a[2]+err)

def bexp(a):
    x=bscale(a,1,2048)
    check(norm_up(x)*4<=UNIT, "exp range")
    p=bc(1)
    for j in range(100,0,-1):
        p=badd(bc(1),bscale(bmul(x,p),1,j))
    # Tail <= 2/(4^101 * 101!) in L1.
    from math import factorial
    check(2*UNIT < 4**101*factorial(101), "exp Taylor tail")
    p=widen(p,1)
    for _ in range(11):
        p=bmul(p,p)
    return p

def interval_transfer():
    from fractions import Fraction as F
    def atan(m):
        x=sum(F((-1)**j,(2*j+1)*m**(2*j+1)) for j in range(96))
        check(UNIT<193*m**193, "Machin remainder")
        return (int(x*UNIT),0,2)
    pi=badd(bscale(atan(5),16),bscale(atan(239),-4))
    ell=bscale(pi,1,32)
    I=bc(0,1)
    N=128
    def propagate(pair,start,step,kappa):
        # P(w)=step*ell*cot(ell*(start+step*w)), P'=-P^2-(step*ell)^2.
        z=bexp(bscale(bmul(I,bmul(ell,start)),2))
        p0=bmul(bmul(I,bmul(step,ell)),bmul(badd(z,bc(1)),binv(badd(z,bc(-1)))))
        P=[p0]
        sh=bmul(step,ell)
        hh=bmul(step,kappa)
        potential=bmul(hh,hh)
        f=[pair[0],bmul(step,pair[1])]
        for j in range(N-1):
            a=bmul(sh,sh) if j==0 else bc(0)
            for i in range((j+2)//2):
                v=bmul(P[i],P[j-i])
                a=badd(a,v if 2*i==j else bscale(v,2))
            P.append(bscale(a,-1,j+1))
            u=bc(0)
            for i in range(j+1):
                u=badd(u,bscale(bmul(P[i+1],f[j-i]),i+1))
            f.append(bscale(badd(bmul(potential,f[j]),bscale(u,5,4)),1,(j+1)*(j+2)))
        # At distance <= 4|step| the nearest multiple of 32 is at least 1/16
        # away. Check with L-infinity lower bounds and an L1 upper bound.
        dist=min(max(abs(start[0]-m*UNIT),abs(start[1])) for m in (-32,0,32))
        check(dist-start[2]-4*norm_up(step)>=UNIT//16 and
              4*norm_up(step)<=UNIT and norm_up(start)<=16*UNIT,"disk geometry")
        # |V| <= (pi/2)^2*256, |kappa^2-lambda V|<1024. The evolution of
        # (f,f'/32) has infinity norm growth <= exp(32) on this disk.
        M=max(norm_up(pair[0]),norm_up(pair[1]))
        tail=((M<<55)>>(2*N))+1
        out=der=bc(0)
        for j,v in enumerate(f):
            out=badd(out,v)
            der=badd(der,bscale(v,j))
        return (widen(out,tail),widen(bmul(der,binv(step)),tail))

    def follow(data,y,segments,kappa):
        for h,count in segments:
            for _ in range(count):
                data=propagate(data,y,h,kappa)
                y=badd(y,h)
        return data,y

    for n in (1,2):
        kap=bscale(pi,2*n)
        half=bexp(bscale(kap,-16))
        p=bmul(half,half)
        # Direct real transfer to the midpoint. Reflection gives S(2x)=2 S(x) S'(x).
        seg=[((UNIT//m,0,0),8) for m in (32,16,8)]+[((UNIT//4,0,0),56)]
        (S,D),y=follow((bc(0),bc(1)),(UNIT//4,0,0),seg,kap)
        check(y==bc(16),"real endpoint")
        real=binv(bscale(bmul(bmul(S,half),bmul(D,half)),2))
        # Independent upper-half-plane solution at y=4i. The periodic series
        # variable z has modulus <1/2 and exp(-4i kappa)=1.
        z=bexp(bscale(ell,-8))
        check(2*norm_up(z)<UNIT,"periodic series ratio")
        C=[bc(1)]
        value,der=bc(1),bscale(kap,-1)
        power=bc(1)
        for j in range(1,451):
            # Sum_{i<j} (j-i) c_i, with |c_i|<=1 by induction.
            u=bc(0)
            for i,v in enumerate(C):
                u=badd(u,bscale(v,j-i))
            C.append(bmul(bscale(u,-5,4*j),binv(bc(j,64*n))))
            power=bmul(power,z)
            part=bmul(C[-1],power)
            value=badd(value,part)
            der=badd(der,bmul(part,badd(bscale(kap,-1),bscale(bmul(I,ell),2*j))))
        # L1 tails <= 2 sum_{j>450}(14+j)2^-j < 1 ulp.
        check(2*(14+452)*UNIT<2**450,"periodic tail")
        seg=[((0,-UNIT//m,0),8) for m in (4,8,16,32)]
        mid,y=follow((widen(value,1),widen(der,1)),bc(0,4),seg,kap)
        check(y==(0,UNIT//4,0),"upper endpoint")
        sides=[]
        for sign in [1,-1]:
            pair,end=follow(mid,y,[((sign*UNIT//128,-UNIT//128,0),32)],kap)
            check(end==(sign*UNIT//4,0,0),"rotation endpoint")
            sides.append(pair)
        (f,fp),(g,gp)=sides
        g,gd,D=[bmul(a,binv(f)) for a in (g,bscale(gp,-1),fp)]
        W=badd(gd,bscale(bmul(D,g),-1))
        pg=bmul(p,g)
        rot=bmul(W,binv(badd(bc(1),bscale(bmul(pg,pg),-1))))
        for a in [real,rot]:
            check(a[0]>0 and (abs(a[1])+a[2])*10**8<a[0],"relative interval width")
        diff=badd(real,bscale(rot,-1))
        check(abs(diff[0])+abs(diff[1])<=diff[2],"independent transfer mismatch")
        check(norm_up(diff)*10**8<real[0]-real[2],"relative comparison")
        lower = {1:552252219, 2:19110441278}[n]
        check(lower*UNIT < (real[0]-real[2])*10**6 and
              (real[0]+real[2])*10**6 < (lower+1)*UNIT,
              "real transfer strictly inside the printed interval")
        lo=(real[0]-real[2])*10**6//UNIT
        hi=(real[0]+real[2])*10**6//UNIT+1
        print(f"PASS  n={n} scaled real and rotated transfer overlap, real in ({lo},{hi})/10^6")


def small_branch_tests():
    # Differential of (eigenvalue, inserted coordinates), at exact rational
    # examples. Fix the squared norm at the value of the unscaled vector.
    count = 0
    for g in range(2, 6):
        k = 2*g-2
        edges = [(i, (i+1) % k) for i in range(k)]
        edges += [(i, i+1) for i in range(0, k, 2)]
        edges = [(i,j) if i % 2 == 0 else (j,i) for i,j in edges]
        for h in range(1, len(edges)+1):
            n = k+h
            v = s.zeros(n,1)
            segments = []
            for e,(i,j) in enumerate(edges):
                f = 1 if e < k-1 else s.Rational(1, 31+e)
                v[i] += f
                v[j] -= f
                if e < h:
                    segments.extend([(i,k+e,f),(k+e,j,f)])
                else:
                    segments.append((i,j,f))
            L = s.zeros(n)
            C = s.zeros(n,len(segments))
            for t,(i,j,f) in enumerate(segments):
                check(v[i] > v[j], "nonzero edge drop")
                w = f/(v[i]-v[j])
                L[i,i] += w
                L[j,j] += w
                L[i,j] -= w
                L[j,i] -= w
                C[i,t] = v[i]-v[j]
                C[j,t] = -C[i,t]
            check(L*v == v and not any(v[k:]), "inserted zeros")
            # (L-I) dv - v dnu = -dL v, v^T dv = 0.
            K = (L-s.eye(n)).row_join(-v).col_join(v.T.row_join(s.zeros(1)))
            check(K.det(method="domain-ge") != 0, "simple graph eigenvalue")
            J = K.inv(method="DM") * (-C).col_join(s.zeros(1,C.cols))
            check(J[k:,:].rank() == h+1, "independent means and eigenvalue")
            count += 1
    check(count == 30, "graph test count")
    print("PASS  30 rational simple graph branches and their full output ranks")


def scattering_tests():
    from itertools import permutations
    A,B,x = s.symbols("A B x")
    P = s.Matrix([[1,1],[0,1]])
    Q = s.Matrix([[1,0],[-A**2,1]])
    R = s.Matrix([[1-B**2*x,B**2*x**2],[-B**2,1+B**2*x]])
    base = 2-A**2-B**2-(A*B*x)**2
    zero((P*Q*R).trace()-base-A**2*B**2*x, "positive triple term")
    zero((P*R*Q).trace()-base+A**2*B**2*x, "negative triple term")
    for h in range(1,9):
        # Charge one extra power of 2 per odd cycle, as in Section 17.
        best = 2*h
        for perm in permutations(range(h)):
            remaining = set(range(h))
            odd = 0
            while remaining:
                i = next(iter(remaining))
                length = 0
                while i in remaining:
                    remaining.remove(i)
                    i = perm[i]
                    length += 1
                odd += length % 2
            best = min(best,h+odd)
        check(best == 2*((h+1)//2), "least parity cost")
    print("PASS  two parabolic triple traces and permutation costs through 8 cusps")


def additional_tests():
    # Polynomial coefficient of the port elimination before division.
    a,b,c,d,r,z,p,A,B=s.symbols('a b c d r z p A B')
    lhs=(r-z*a)*B-(z*r*d-z**2*(a*d-b*c))*A
    zero(lhs-(r-z*a)*(B-z*(c*p+d*A))-z*c*(r*p-z*(a*p+b*A)),
         "port identity without division")
    # Highest angular frequency in the degree-j term (Laurent variable X).
    X=s.symbols("X")
    sn,cs=(X-1/X)/(2*s.I),(X+1/X)/2
    for j in range(1,13):
        source=sn**j if j%2 else cs*sn**(j-1)
        for term,sgn in [(source,-1),(cs**j,1)]:
            poly=s.expand(X**j*term)
            high=poly.coeff(X,2*j)
            check(high!=0 and poly.coeff(X,0)==sgn*high,"wedge harmonic")
    # Coefficients in the smoothed counting comparison.
    t,h,L=s.symbols("t h L",positive=True)
    density=s.diff(-h*t*s.log(t)+h*(1-s.log(2))*t-t*L,t)
    zero(density+h*s.log(t)+h*s.log(2)+L,"count derivative")
    zero((h+2)*s.log(2)-(h*s.log(2)+L)-s.log(4)+L,"coefficient difference")
    check(s.Rational(3,2)**4>4,"horoball product")
    # Permutation monodromy in the elementary abelian cover.
    G=set(range(8))
    H={0,3,5,6}
    C={0,7}
    def orbits(K):
        return {frozenset(x^k for k in K) for x in G}
    def ramification(K):
        sheets=orbits(K)
        def moves(A,e):
            return frozenset(x^e for x in A)!=A
        counts=[sum(moves(A,e) for A in sheets)//2 for e in [1,2,4,7]]
        return 2*len(sheets)-sum(counts),len(sheets)-counts[-1]
    check(H&C=={0} and {x^y for x in H for y in C}==G,"split cover")
    check([ramification(K) for K in [{0},H,C]]==[(0,4),(0,1),(2,4)],
          "Euler characteristics and cusp counts")
    print("PASS  port polynomial, 12 angular frequencies, counting coefficients and cover")


if __name__=="__main__":
    branch_tests()
    graph_tests()
    collar_tests()
    transmission_tests()
    cone_tests()
    elimination_tests()
    interval_transfer()
    additional_tests()
    small_branch_tests()
    scattering_tests()
    print("These finite checks do not certify a metric, a spectral gap or generic absence.")

