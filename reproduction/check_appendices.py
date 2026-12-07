"""Independent algebra and numerical stress checks for the supplementary proofs."""
from fractions import Fraction
import sympy as sp
import mpmath as mp

q, t, b, s = sp.symbols("q t b s", positive=True)
for k in (3, 4):
    denominator = t**k + (1-t)**k
    q_transform = t**k / denominator
    slope = k*t**(k-1)*(1-t)**(k-1)/denominator**2
    assert sp.simplify(sp.diff(q_transform,t)-slope)==0
    assert sp.simplify(q_transform/(1-q_transform)-(t/(1-t))**k)==0
    # Check the powered and desingularized branch at an exact rational power.
    powered = q_transform**sp.Rational(3,5)
    assert sp.simplify(sp.diff(powered,t)*q_transform-powered*sp.Rational(3,5)*slope)==0
print('PASS Appendix B transforms and power derivatives for cubic and quartic covers')
m, u, v = sp.symbols('m u v',positive=True)
g = lambda z:z*sp.log(z)
cost = g(m-u-v)-g(m-u)-g(m-v)+g(m)
assert sp.simplify(sp.diff(cost,u,v) - 1/(m-u-v))==0
assert sp.simplify(cost.subs(u,0))==0 and sp.simplify(cost.subs(v,0))==0
print('PASS Appendix E mixed derivative and zero-offset identities')
a, b, H, L = sp.symbols('a b H L',positive=True)
A, B = -b*sp.log(b), -a*sp.log(a)
assert sp.simplify(A*sp.log(b)+B*sp.log(a)+b*sp.log(b)**2+a*sp.log(a)**2)==0
assert sp.simplify(sp.diff(s*sp.log(s/(a*b))-s,s) - sp.log(s/(a*b)))==0
print('PASS Appendix D quadratic root coefficients and residual derivative')
mp.mp.dps=230
for prior in ('0.0001','0.1','0.5'):
    r=mp.mpf(prior); m=1-r
    for exponents in [(4,6),(6,50),(4,150),(90,10),(40,70)]:
        u,v=(mp.mpf(10)**(-n) for n in exponents)
        c=lambda z:z*mp.log(z)
        exact=c(m-u-v)-c(m-u)-c(m-v)+c(m)
        ratio=exact*m/(u*v)
        tolerance=mp.mpf('1e-55')
        assert 1-tolerance <= ratio <= m/(m-u-v)+tolerance
print('PASS Appendix E numerical stress samples, including asymmetric scales')
