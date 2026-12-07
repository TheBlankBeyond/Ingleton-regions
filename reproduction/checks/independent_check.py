"""Independent Arb interval verification of the biased AND comparison.

Requires python-flint.  Root bracketing uses rational endpoints and checks
both signs; the information is computed from likelihood ratios, and the
implicit derivative is derived from the entropy derivatives.
"""
from fractions import Fraction as Q
from functools import lru_cache
from flint import arb, ctx

ctx.prec = 192

def ball(q):
    return arb(q.numerator) / arb(q.denominator)

def H(x):
    return -x*x.log() - (1-x)*(1-x).log()

def Hp(x):
    return ((1-x)/x).log()

def F(p, t):
    return -p*(p/t).log() - (t-p)*(1-p/t).log() - H(p)/2

@lru_cache(maxsize=None)
def bracket(p):
    # Entirely rational, exact endpoints: F(p,p)= -H(p)/2 <0,
    # F(p,1)= H(p)/2 >0. Strict signs determine every update.
    lo, hi = p, Q(1)
    P = ball(p)
    for k in range(100):
        mid = (lo+hi)/2
        f = F(P, ball(mid))
        if f < 0: lo = mid
        elif f > 0: hi = mid
        else: raise ArithmeticError(('undecided root sign', p, mid, f))
    return lo, hi

def I(p,t):
    # Each factor is an interval enclosure of a likelihood ratio.
    off = t-p
    w = 1-2*t+p
    if not (p>0 and off>0 and w>0 and t<1):
        return None
    d = p-t*t
    def phi(x):
        return (1+x)*(1+x).log()-x
    return (t*t*phi(d/(t*t)) + 2*t*(1-t)*phi(-d/(t*(1-t)))
            + (1-t)**2*phi(d/(1-t)**2))

def derivative(p,t):
    off = t-p
    w = 1-2*t+p
    if not (p>0 and off>0 and w>0 and t<1): return None
    # Implicit function theorem applied to F=t H(p/t)-H(p)/2.
    x = p/t
    tp = (Hp(p)/2-Hp(x))/(-((1-x).log()))
    # Differentiate 2H(t)-H(p, t-p, t-p, 1-2t+p).
    zp = (p*w/off**2).log()
    zt = 2*(off*(1-t)/(t*w)).log()
    z = I(p,t)
    return (zp+zt*tp)/H(p) - z*Hp(p)/H(p)**2

def interval(a,b):
    return ball(a).union(ball(b))

def run():
    fairlo,fairhi = bracket(Q(1,2))
    fair = I(ball(Q(1,2)),interval(fairlo,fairhi))/H(ball(Q(1,2)))
    assert fair > 0
    tail = (1+ball(Q(1,2**40))+1/(1-ball(Q(1,2**20)))**2)/(40*arb.const_log2())
    assert fair-tail > 0
    print('fair', fair, 'tail', tail, flush=True)
    def cover(initial, mode):
        stack=initial[:]; count=0; leaves=0; mindepth=999; maxdepth=0; minimum=None
        while stack:
            a,b,depth=stack.pop()
            lo,_=bracket(a); _,hi=bracket(b)
            p=interval(a,b); t=interval(lo,hi)
            if mode == 'value':
                z=I(p,t)
                test=None if z is None else fair-z/H(ball(a)).union(H(ball(b)))
            else:
                test=derivative(p,t)
            count+=1
            if test is not None and test>0:
                leaves+=1; mindepth=min(mindepth,depth); maxdepth=max(maxdepth,depth)
                v=test.lower(); minimum = v if minimum is None else minimum.min(v)
            else:
                if depth>=60: raise ArithmeticError((mode,a,b,depth,test))
                m=(a+b)/2
                stack.extend(((a,m,depth+1),(m,b,depth+1)))
            if count % 10000 == 0: print(mode, count, 'queue',len(stack),flush=True)
        print(mode, 'boxes',count, 'leaves',leaves, 'splits min/max',mindepth,maxdepth, 'minimum',minimum,flush=True)
    cover([(Q(1,2**k),Q(1,2**(k-1)),0) for k in range(3,41)]+[(Q(1,4),Q(3,8),0)],'value')
    cover([(Q(3,8),Q(1,2),0)],'derivative')

if __name__ == '__main__': run()
