"""Arb-free interval certificate using only Python's decimal and fractions.

Assumes CPython/libmpdec satisfies documented correctly rounded arithmetic and
Decimal.ln is correctly rounded with ROUND_HALF_EVEN. Ln results are expanded by
one representable decimal on each side; all other operations are directed.
"""
from decimal import Decimal, Context, ROUND_FLOOR, ROUND_CEILING, ROUND_HALF_EVEN
from fractions import Fraction as Q
import math
from functools import lru_cache

PREC = 55
DOWN = Context(prec=PREC, rounding=ROUND_FLOOR)
UP = Context(prec=PREC, rounding=ROUND_CEILING)
NEAR = Context(prec=PREC, rounding=ROUND_HALF_EVEN)
D = Decimal

class IV:
    __slots__=('lo','hi')
    def __init__(self, a, b=None):
        if isinstance(a, Q):
            n,d = D(a.numerator),D(a.denominator)
            self.lo,self.hi=DOWN.divide(n,d),UP.divide(n,d)
        elif isinstance(a, IV): self.lo,self.hi=a.lo,a.hi
        else: self.lo=self.hi=D(a)
        if b is not None: self.hi = b.hi if isinstance(b,IV) else D(b)
    def __add__(a,b):
        b=IV(b); r=IV(0); r.lo=DOWN.add(a.lo,b.lo); r.hi=UP.add(a.hi,b.hi); return r
    __radd__=__add__
    def __neg__(a):
        r=IV(0); r.lo=a.hi.copy_negate(); r.hi=a.lo.copy_negate(); return r
    def __sub__(a,b): return a + -IV(b)
    def __rsub__(a,b): return IV(b) + -a
    def __mul__(a,b):
        b=IV(b); r=IV(0)
        r.lo=min(DOWN.multiply(x,y) for x in (a.lo,a.hi) for y in (b.lo,b.hi))
        r.hi=max(UP.multiply(x,y) for x in (a.lo,a.hi) for y in (b.lo,b.hi))
        return r
    __rmul__=__mul__
    def __truediv__(a,b):
        b=IV(b)
        if b.lo<=0<=b.hi: raise ArithmeticError('division through zero')
        r=IV(0)
        r.lo=min(DOWN.divide(x,y) for x in (a.lo,a.hi) for y in (b.lo,b.hi))
        r.hi=max(UP.divide(x,y) for x in (a.lo,a.hi) for y in (b.lo,b.hi))
        return r
    def __rtruediv__(a,b): return IV(b)/a
    def __pow__(a,n):
        if n != 2: raise ValueError(n)
        if a.lo>=0: return a*a
        if a.hi<=0: return (-a)*(-a)
        r=IV(0); r.hi=max(UP.multiply(a.lo,a.lo),UP.multiply(a.hi,a.hi)); return r
    def log(a):
        if a.lo<=0: raise ArithmeticError('log nonpositive')
        r=IV(0)
        r.lo=NEAR.next_minus(NEAR.ln(a.lo))
        r.hi=NEAR.next_plus(NEAR.ln(a.hi))
        return r
    def __repr__(a): return '['+str(a.lo)+', '+str(a.hi)+']'

def hull(a,b):
    a,b=IV(a),IV(b)
    r=IV(0); r.lo=min(a.lo,b.lo);r.hi=max(a.hi,b.hi);return r

def H(x): return -x*x.log()-(1-x)*(1-x).log()
def Hp(x): return ((1-x)/x).log()
def F(p,t): return -p*(p/t).log()-(t-p)*(1-p/t).log()-H(p)/2

@lru_cache(maxsize=None)
def root(p):
    # Floating point only proposes a candidate, never certifies an endpoint.
    # The exact-rational candidate +/- eps must pass interval sign checks.
    pp=float(p)
    target=(-pp*math.log(pp)-(1-pp)*math.log1p(-pp))/2
    lo,hi=pp,1.0
    for _ in range(55):
        mid=(lo+hi)/2
        v=-pp*math.log(pp/mid)-(mid-pp)*math.log1p(-pp/mid)-target
        if v<0: lo=mid
        else: hi=mid
    guess=Q.from_float((lo+hi)/2)
    eps=Q(1,2**44)
    P=IV(p)
    for _ in range(40):
        a=max(p,guess-eps); b=min(Q(1),guess+eps)
        negative=(a==p or F(P,IV(a)).hi<0)
        positive=(b==1 or F(P,IV(b)).lo>0)
        if negative and positive: return a,b
        eps*=2
    raise ArithmeticError(('root signs',p,a,b))

def I(p,t):
    off=t-p; w=1-2*t+p
    if not (p.lo>0 and off.lo>0 and w.lo>0 and t.hi<1): return None
    d=p-t*t
    def phi(x): return (1+x)*(1+x).log()-x
    return t*t*phi(d/(t*t))+2*t*(1-t)*phi(-d/(t*(1-t)))+(1-t)**2*phi(d/(1-t)**2)

def deriv(p,t):
    off=t-p; w=1-2*t+p
    if not (p.lo>0 and off.lo>0 and w.lo>0 and t.hi<1): return None
    x=p/t
    tp=(Hp(p)/2-Hp(x))/(-(1-x).log())
    zp=(p*w/(off**2)).log()
    zt=2*(off*(1-t)/(t*w)).log()
    return (zp+zt*tp)/H(p)-I(p,t)*Hp(p)/(H(p)**2)

def cover(initial, fair, mode):
    stack=initial[:]; count=leaves=0; minimum=None; maxdepth=0
    while stack:
        a,b,depth=stack.pop()
        lo,_=root(a); _,hi=root(b)
        p,t=hull(a,b),hull(lo,hi)
        try:
            if mode=='value':
                z=I(p,t)
                test=None if z is None else fair-z/hull(H(IV(a)),H(IV(b)))
            else: test=deriv(p,t)
        except ArithmeticError:
            # An overly wide box can cross a log or division boundary.
            test=None
        count+=1
        if test is not None and test.lo>0:
            leaves+=1; maxdepth=max(maxdepth,depth)
            minimum=test.lo if minimum is None else min(minimum,test.lo)
        else:
            if depth>=60: raise ArithmeticError((mode,a,b,test))
            m=(a+b)/2; stack.extend(((a,m,depth+1),(m,b,depth+1)))
        if count%1000==0: print(mode, count, 'leaves',leaves,flush=True)
    print(mode,'boxes',count,'leaves',leaves,'max split depth',maxdepth,'min margin',minimum,flush=True)

def main():
    p=IV(Q(1,2)); lo,hi=root(Q(1,2))
    fair=I(p,hull(lo,hi))/H(p)
    small=IV(Q(1,2**40)); sqsmall=IV(Q(1,2**20))
    tail=(1+small+1/(1-sqsmall)**2)/(40*IV(2).log())
    assert (fair-tail).lo>0
    print('fair',fair,'tail',tail,flush=True)
    cover([(Q(1,2**k),Q(1,2**(k-1)),0) for k in range(3,41)]+[(Q(1,4),Q(3,8),0)],fair,'value')
    cover([(Q(3,8),Q(1,2),0)],fair,'derivative')

if __name__=='__main__': main()
