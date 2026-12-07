"""Interval global checker for asymmetric fair-bit dual majorants.

Coordinates are posterior probabilities, represented globally by q(t)=t^2/
[t^2+(1-t)^2].  The majorant is given as sum(weight*f_i(q)*f_j(r)),
where f=(1,F,u,uF,F-1/2,u²,u⁴,uF²,u³,u³F), u=2q-1, F=1-h(q)/ln2.
Coefficients may themselves be Arb intervals enclosing a parameter rectangle.
All local contact boxes must be certified separately, uniformly over that
rectangle, before passing local_passed=True.  This module does not prove the
contact identities, construct the dual, or verify posterior moments.
"""
from functools import lru_cache
from flint import arb

ZERO=arb(0)
ONE=arb(1)


def verify_asymmetric(*, s, d, c_left, c_right, m_left, m_right,
                      terms, q_contact, r_contact, radii,
                      local_passed, max_depth=45):
    """Prove majorant >= max_class kernel uniformly over a parameter box.

    Kernel = [2 P(a|q)P(a|r)*exp(d*class_score)]**s
             *exp(c_left*(F(q)-m_left)+c_right*(F(r)-m_right)).
    Simultaneous complement is the only assumed symmetry; no observer-swap
    symmetry is used.  Four contact neighborhoods are (0,0), (1-q0,0),
    (0,1-r0), (q0,r0) in the lower wedge.  `radii` is (corner,mixed,inside)
    in posterior coordinates.  Returns subdivision counts, or raises.
    """
    s,d,c_left,c_right,m_left,m_right = map(arb,(s,d,c_left,c_right,m_left,m_right))
    q_contact,r_contact=arb(q_contact),arb(r_contact)
    e0,e1,et,e2=map(arb,radii)
    terms=[(arb(w),int(i),int(j)) for w,i,j in terms]
    if not local_passed:
        raise ValueError('Uniform local contact certification is required')
    if not (s>0 and d>=0 and 0<q_contact<arb(1)/2 and
            0<r_contact<arb(1)/2 and e0>0 and e1>0 and e2>0):
        raise ValueError('Uncertified exponent, tilt, contacts, or radii')
    if any(not (0<=i<10 and 0<=j<10) for _,i,j in terms):
        raise ValueError('Feature index must lie in 0,...,9')

    def power_range(lo,hi,power):
        if lo==0:
            if power<0:
                # The direct test or subdivision handles this endpoint cell.
                return arb("nan")
            return ZERO.union(hi**power) if hi!=0 else ZERO
        return (lo**power).union(hi**power)

    def xlog(x,lo,hi):
        if lo==0:
            if hi<arb(1)/3:
                # t log(t) decreases between zero and 1/e.
                return (hi*hi.log()).union(ZERO) if hi>0 else ZERO
            return (-ONE).union(ZERO)
        return x*x.log()

    def q_at(t):
        return t**2/(t**2+(1-t)**2)

    @lru_cache(maxsize=150000)
    def basis(i,level,point,side):
        lo=arb(i)/(2**level); hi=arb(i+1)/(2**level)
        if point: lo=hi=(lo+hi)/2
        t=lo.union(hi); v=(1-hi).union(1-lo)
        den=t**2+v**2
        qlo,qhi=q_at(lo),q_at(hi)
        q=qlo.union(qhi); rem=(1-qhi).union(1-qlo)
        def deficit(z):
            if z==0 or z==1: return ONE
            return ONE+(z*z.log()+(1-z)*(1-z).log())/arb.const_log2()
        a=deficit(qlo).union(deficit(qhi))
        if not (hi<=ONE/2 or lo>=ONE/2): a=a.union(ZERO)
        dq=2*t*v/den**2
        da=4*(v*xlog(t,lo,hi)-t*xlog(v,1-hi,1-lo))/(den**2*arb.const_log2())
        u,du=2*q-1,2*dq
        vals=[ONE,a,u,u*a,a-ONE/2,u*u,u**4,u*a*a,u**3,u**3*a]
        ders=[ZERO,da,du,du*a+u*da,da,2*u*du,4*u**3*du,du*a*a+2*u*a*da,3*u**2*du,3*u**2*du*a+u**3*da]
        c=c_left if side==0 else c_right
        # Lower-wedge class 0 branch, k(q)= (1-q)^s exp(s*d*(-u*q)+c*F).
        y,ylo,yhi,other=v,1-hi,1-lo,t
        xpower=power_range(ylo,yhi,2*s)/den**s
        xder=-2*s*power_range(ylo,yhi,2*s-1)*other/den**(s+1)
        exponent=s*d*(-u*q)+c*a
        dk=s*d*(-du*q-u*dq)+c*da
        ef=exponent.exp()
        vals.append(xpower*ef)
        ders.append((xder+xpower*dk)*ef)
        return vals,ders,qlo,qhi

    scalar=2**s*(-c_left*m_left-c_right*m_right).exp()
    def product(X,Y):
        return sum((w*X[i]*Y[j] for w,i,j in terms),ZERO)-scalar*X[10]*Y[10]

    def inside(lo,hi,center,radius):
        return lo>=center-radius and hi<=center+radius

    def local(xl,xh,yl,yh):
        return ((xh<=e0 and yh<=e0) or
                (inside(xl,xh,1-q_contact,et) and yh<=e1) or
                (xh<=e1 and inside(yl,yh,1-r_contact,et)) or
                (inside(xl,xh,q_contact,e2) and inside(yl,yh,r_contact,e2)))

    # Half-square q+r<=1 is enough by simultaneous reflection; observer swaps
    # are NOT assumed, so both mixed-contact neighborhoods remain present.
    stack=[(i,j,3) for i in range(8) for j in range(8)]
    counts=dict(symmetry=0,local=0,direct=0,taylor=0,split=0)
    deepest=0
    while stack:
        i,j,level=stack.pop(); N=2**level
        if i+j>=N:
            counts['symmetry']+=1; continue
        deepest=max(deepest,level)
        X,DX,xl,xh=basis(i,level,False,0)
        Y,DY,yl,yh=basis(j,level,False,1)
        if local(xl,xh,yl,yh):
            counts['local']+=1; continue
        if product(X,Y)>0:
            counts['direct']+=1; continue
        Xm=basis(i,level,True,0)[0]; Ym=basis(j,level,True,1)[0]
        mid=product(Xm,Ym)
        loss=(product(DX,Y).abs_upper()+product(X,DY).abs_upper())/(2*N)
        if loss.is_finite() and mid>loss:
            counts['taylor']+=1; continue
        if level>=max_depth:
            raise ArithmeticError(f'Unverified cell {(i,j,level)} q={(xl,xh)} r={(yl,yh)} gap={mid}')
        counts['split']+=1
        stack.extend((2*i+di,2*j+dj,level+1) for di in (0,1) for dj in (0,1))
    return counts,deepest


def expand_asym13(beta):
    if len(beta)!=13: raise ValueError('Expected 13 coefficients')
    b=list(map(arb,beta))
    pairs=[(0,0),(1,0),(0,1),(1,1),(2,2),(3,2),(2,3),(7,2),(2,7),(8,2),(2,8),(9,2),(2,9)]
    return [(w,i,j) for w,(i,j) in zip(b,pairs,strict=True)]
