"""Exact Arb certificate that the normalized AND midpoint bound peaks at p=1/2."""
from functools import lru_cache

from flint import arb, ctx

ONE = arb(1)
HALF = ONE/2


def h(p):
    if p==0 or p==1:
        return arb(0)
    return -p*p.log()-(1-p)*(1-p).log()


def t_bracket(p):
    """Dyadic bisection for t h(p/t)=h(p)/2, at an exact prior p."""
    if not p.is_exact():
        raise ValueError("The bisection requires an exact prior")
    low,high=p,p.sqrt().upper()
    target=h(p)/2
    for _ in range(64):
        mid=(low+high)/2
        test=mid*h(p/mid)-target
        if test>0:
            high=mid
        elif test<0:
            low=mid
        else:
            break
    return low,high


def information(p,t):
    """Stable exact relative-entropy expression using log1p."""
    difference=p-t*t
    off=t-p
    corner=1-2*t+p
    if not (off>0 and corner>0):
        return arb.nan()
    return (p*(p/(t*t)).log()
            +2*off*(-difference/(t*(1-t))).log1p()
            +corner*(difference/(1-t)**2).log1p())


def ratio(p,t):
    return information(p,t)/h(p)


def ratio_derivative(p,t):
    """Implicit derivative, with stable log-ratios for all log terms."""
    hp=((1-p)/p).log()
    off=t-p
    corner=1-2*t+p
    if not (off>0 and corner>0 and p/t<1):
        return arb.nan()
    diff=p-t*t
    tp=(p*(1-p)/(off*off)).log()/(-2*(-p/t).log1p())
    zp=(p*corner/(off*off)).log()
    zt=2*(-diff/(corner*t)).log1p()
    ent=h(p)
    val=information(p,t)
    return (zp+zt*tp)/ent-val*hp/(ent*ent)


def certify():
    ctx.prec = 192
    tlo,thi=t_bracket(HALF)
    fair=ratio(HALF,tlo.union(thi))
    small=ONE/2**40
    # From t²>=p exp(-1-p), t<=sqrt(p), and dropping the nonpositive
    # off-diagonal term. Use h(p)>=p log(1/p) for this entire range.
    tail=(1+small+1/(1-small.sqrt())**2)/(40*arb.const_log2())
    if not tail<fair:
        raise ArithmeticError("Rare-prior inequality did not verify")

    @lru_cache(maxsize=100000)
    def endpoint(integer,level):
        return t_bracket(arb(integer)/(2**level))

    def solve(initial,mode):
        stack=initial.copy()
        visited=accepted=max_depth=0
        low_margin=None
        while stack:
            i,j,level=stack.pop()
            p0,p1=arb(i)/2**level,arb(j)/2**level
            p=p0.union(p1)
            # t(p) is increasing, proved independently of the numeric check.
            t=endpoint(i,level)[0].union(endpoint(j,level)[1])
            if mode=='derivative':
                gap=ratio_derivative(p,t)
            else:
                # Entropy is increasing on this domain.
                gap=fair-information(p,t)/h(p0).union(h(p1))
            visited+=1
            max_depth=max(max_depth,level)
            if gap>0:
                accepted+=1
                lower=gap.lower()
                low_margin=lower if low_margin is None else low_margin.min(lower)
            elif level>=80:
                raise ArithmeticError(f"Unresolved {mode} box: {(i,j,level)}")
            else:
                stack.append((2*i,i+j,level+1))
                stack.append((i+j,2*j,level+1))
        print(mode, "boxes", visited, "accepted", accepted, "max dyadic level", max_depth,
              "min proved margin", low_margin,flush=True)

    # Values on [2^-40,3/8], then monotonicity on [3/8,1/2].
    solve([(1,2,k) for k in range(3,41)]+[(2,3,3)],'value')
    solve([(3,4,3)],'derivative')
    print("rare upper",tail,"fair ratio",fair,flush=True)


if __name__=='__main__':
    certify()
