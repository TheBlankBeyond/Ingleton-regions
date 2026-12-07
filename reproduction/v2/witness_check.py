"""Exact rational support checks and an Arb enclosure of the analytical midpoint."""
from fractions import Fraction as Q
from math import prod
from flint import arb, ctx, fmpq

def table(alpha, beta):
    half = Q(1, 2)
    s = max(half, alpha * beta)
    law = {(0, 0, 0): 1 - alpha - beta + s, (0, 0, 1): alpha - s,
           (0, 1, 0): beta - s, (0, 1, 1): s - half, (1, 1, 1): half}
    assert sum(law.values()) == 1 and min(law.values()) >= 0
    return {k: mass for k, mass in law.items() if mass}

half, one = Q(1, 2), Q(1)
grid = [half, Q(3, 5), Q(2, 3), Q(3, 4), Q(4, 5), Q(5, 6), one]
for alpha in grid:
    for beta in grid:
        law = table(alpha, beta)
        assert sum(v for (a,c,d),v in law.items() if a) == half
        assert sum(v for (a,c,d),v in law.items() if c) == beta
        assert sum(v for (a,c,d),v in law.items() if d) == alpha
        assert all(not a or (c and d) for a,c,d in law)
        corner = alpha in (half,one) and beta in (half,one)
        edge = alpha in (half,one) or beta in (half,one)
        expected = 2 if corner else 3 if edge else 5 if alpha*beta>half else 4
        assert len(law)==expected
        if alpha*beta >= half:
            for c in (0,1):
                for d in (0,1):
                    assert sum(v for (a,i,j),v in law.items() if i==c and j==d)==prod((beta if c else 1-beta, alpha if d else 1-alpha))
print("Rational witness table: all 49 parameter pairs passed, including strict plateau, frontier, edges and corners.")

ctx.prec = 320
def ball(q):
    return arb(fmpq(q.numerator,q.denominator))
def h(t):
    return -t*t.log()-(1-t)*(1-t).log()
target = arb(2).log()/2
low,high = half,one
for _ in range(220):
    mid=(low+high)/2
    b=ball(mid)
    residual=b*h(1/(2*b))-target
    if residual>0:
        high=mid
    elif residual<0:
        low=mid
    else:
        raise ArithmeticError("undecided bisection comparison")
beta=ball(low).union(ball(high))
cells=[arb(3)/2-2*beta,beta-arb(1)/2,beta-arb(1)/2,arb(1)/2]
cost=2*h(beta)+sum(m*m.log() for m in cells)
assert cost > arb("0.063020711937560779309688521589") and cost < arb("0.063020711937560779309688521590")
print("Midpoint beta",beta,"\nExact expression evaluated in nats",cost)
