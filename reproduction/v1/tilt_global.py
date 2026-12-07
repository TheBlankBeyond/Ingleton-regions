"""Exhaustive Arb check on the complement of the analytical contact neighborhoods.

Use q(t)=t^4/(t^4+(1-t)^4) to make entropy and tilted power kernels
continuously differentiable even at t=0,1. Every accepted box is discharged
by a strict interval comparison, symmetry, or the checked local lemmas.
"""
from functools import lru_cache
from flint import arb, ctx
from tilt_exact import deficit, rational

ONE = arb(1)
ZERO = arb(0)


def verify_square(tilt, beta, radii, max_depth=45):
    s = tilt.power
    c = tilt.entropy_coefficient
    d = tilt.class_coefficient
    if not (4*s > 1 and d >= 0 and len(beta) == 8):
        raise ArithmeticError("Unexpected certificate parameters")

    def power_range(left, right, power):
        if left == 0:
            return ZERO.union(right ** power) if right != 0 else ZERO
        return (left**power).union(right**power)

    def x3log(x, lo, hi):
        # -t log(t)<=1 for 0<t<=1, hence t^3 log(t) >= -hi^2.
        return (-(hi**2)).union(ZERO) if lo == 0 else x**3*x.log()

    def q_at(t):
        return t**4 / (t**4+(1-t)**4)

    @lru_cache(maxsize=100000)
    def basis(i, level, point):
        lo = arb(i) / (2**level)
        hi = arb(i+1) / (2**level)
        if point:
            lo = hi = (lo+hi)/2
        t = lo.union(hi)
        v = (1-hi).union(1-lo)
        den = t**4 + v**4
        qlo, qhi = q_at(lo), q_at(hi)
        q = qlo.union(qhi)
        rem = (1-qhi).union(1-qlo)
        a = deficit(qlo).union(deficit(qhi))
        # Grid begins on either side of 1/2, where F has its extremum.
        if not (hi <= ONE/2 or lo >= ONE/2):
            a = a.union(ZERO)
        dq = 4*t**3*v**3 / den**2
        da = 16*(v**3*x3log(t,lo,hi) - t**3*x3log(v,1-hi,1-lo)) / (den**2*arb.const_log2())
        u, du = 2*q-1, 2*dq
        # Values, derivatives for the separable feature basis.
        vals = [ONE, a, u, u*a, a-ONE/2, u*u, u**4, u*a*a]
        ders = [ZERO, da, du, du*a+u*da, da, 2*u*du, 4*u**3*du, du*a*a+2*u*a*da]
        # Branch factors for K=2^s exp(-c) k(q)k(r).
        for positive in (True,False):
            y, ylo, yhi, other, sign = (t,lo,hi,v,1) if positive else (v,1-hi,1-lo,t,-1)
            xpower = power_range(ylo,yhi,4*s) / den**s
            xder = sign*4*s*power_range(ylo,yhi,4*s-1)*other**3/den**(s+1)
            kexp = s*d*(u*rem if positive else -u*q) + c*a
            dk = s*d*(du*rem-u*dq if positive else -du*q-u*dq)+c*da
            ef = kexp.exp()
            vals.append(xpower*ef)
            ders.append((xder+xpower*dk)*ef)
        return vals,ders,qlo,qhi

    # Symmetric separable terms for the eight published zero-moment features.
    pairs = [(0,0,0),(1,1,0),(2,1,1),(3,2,2),(4,3,2),
             (5,4,5),(6,4,6),(7,7,2)]
    terms=[]
    for k,i,j in pairs:
        terms.append((beta[k],i,j))
        if i!=j:
            terms.append((beta[k],j,i))
    scalar = 2**s*(-c).exp()
    def product(X,Y,branch):
        total=sum((w*X[i]*Y[j] for w,i,j in terms),ZERO)
        return total-scalar*X[branch]*Y[branch]

    t0=tilt.q0
    e0,e1,e2=map(rational,radii)
    def inside(lo,hi,center,e):
        return lo>=center-e and hi<=center+e
    def local(xl,xh,yl,yh):
        # Canonical wedge q<=r and q+r<=1. Include the whole cell, not just its center.
        return ((xh<=e0 and yh<=e0) or
                (xh<=e1 and inside(yl,yh,1-t0,e1)) or
                (inside(xl,xh,t0,e2) and inside(yl,yh,t0,e2)))

    stack=[(i,j,3) for i in range(8) for j in range(8)]
    counts=dict(symmetry=0,local=0,direct=0,taylor=0,split=0)
    deepest=0
    while stack:
        i,j,level=stack.pop()
        N=2**level
        # q(1-t)=1-q(t); the polynomial and class-max kernel are symmetric.
        if i>=j+1 or i+j>=N:
            counts["symmetry"]+=1
            continue
        deepest=max(level,deepest)
        X,DX,xl,xh=basis(i,level,False)
        Y,DY,yl,yh=basis(j,level,False)
        if local(xl,xh,yl,yh):
            counts["local"]+=1
            continue
        # In the wedge q+r<=1 the maximizing class is 0 since d>=0.
        # Checking that branch on the full rectangular cell covers its wedge intersection.
        branch=9
        if product(X,Y,branch)>0:
            counts["direct"]+=1
            continue
        Xm=basis(i,level,True)[0]; Ym=basis(j,level,True)[0]
        mid=product(Xm,Ym,branch)
        # Certified midpoint mean-value enclosure for the entire cell.
        loss=(product(DX,Y,branch).abs_upper()+product(X,DY,branch).abs_upper())/(2*N)
        if mid>loss:
            counts["taylor"]+=1
            continue
        if level>=max_depth:
            raise ArithmeticError(f"Unverified cell {(i,j,level)}: q={xl,xh}; r={yl,yh}; midpoint gap={mid}")
        counts["split"]+=1
        stack.extend((2*i+di,2*j+dj,level+1) for di in (0,1) for dj in (0,1))
    print("All nonlocal cells verified:",counts,"maximum dyadic level",deepest,flush=True)
    return counts
