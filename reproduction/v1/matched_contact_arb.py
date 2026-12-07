"""Rigorous local sign checks for the eight-feature matched MAP majorant.

Requires python-flint. This module checks local regularity, assuming the
parameters have exact contact values and tangencies by their construction.
Arb inputs should enclose the exact defining parameters.
"""
from flint import arb

HALF = arb(1)/2


def entropy_deficit(q):
    if q == 0 or q == 1:
        return arb(1)
    return 1+(q*q.log()+(1-q)*(1-q).log())/arb.const_log2()


def slope(q):
    return (q/(1-q)).log()/arb.const_log2()


def curvature(q):
    return 1/(q*(1-q)*arb.const_log2())


def interval(lo, hi):
    return lo.union(hi)


def kernel(q, r, a, b, s, c, plus):
    base = 2*q*r if plus else 2*(1-q)*(1-r)
    return (s*base.log()+c*(a+b-1)).exp()


def feature_partials(q, r, a, b, beta):
    """Take derivatives treating q,r and their deficits a,b independently."""
    _,B,C,D,E,F,G,J = beta
    u,v = 2*q-1,2*r-1
    a_partial = B+C*b+E*u*v+F*v**2+G*v**4+2*J*u*v*a
    q_partial = 2*v*(D+E*(a+b)+J*(a*a+b*b))+4*u*F*(b-HALF)+8*u**3*G*(b-HALF)
    return q_partial,a_partial


def endpoint_bound(q,r,a,b,s,c,beta):
    """Control replacing q by 1, with deficit a replaced separately."""
    k = kernel(q,r,a,b,s,c,True)
    p_q,p_a = feature_partials(q,r,a,b,beta)
    return p_q-k*s/q, p_a-k*c


def gap_hessian(q,r,a,b,s,c,beta,plus,mixed=True):
    _,_,C,D,E,F,G,J = beta
    u,v = 2*q-1,2*r-1
    p_q,p_a = feature_partials(q,r,a,b,beta)
    a1,a2 = slope(q),curvature(q)
    q_q,q_a,a_a = 8*(b-HALF)*(F+6*G*u**2),2*v*(E+2*J*a),2*J*u*v
    polynomial_qq = q_q+2*q_a*a1+a_a*a1*a1+p_a*a2
    k = kernel(q,r,a,b,s,c,plus)
    qbase = q if plus else 1-q
    qlog = (s/qbase if plus else -s/qbase)+c*a1
    kernel_qq = k*(qlog*qlog-s/(qbase*qbase)+c*a2)
    if not mixed:
        return polynomial_qq-kernel_qq
    b1 = slope(r)
    q_r = 4*(D+E*(a+b)+J*(a*a+b*b))
    q_b = 2*v*(E+2*J*b)+4*u*F+8*u**3*G
    a_r = 2*u*(E+2*J*a)+4*v*F+8*v**3*G
    polynomial_qr = q_r+q_b*b1+a_r*a1+C*a1*b1
    rbase = r if plus else 1-r
    rlog = (s/rbase if plus else -s/rbase)+c*b1
    return polynomial_qq-kernel_qq, polynomial_qr-k*qlog*rlog


def regular_box(t, radius):
    low, high = t-radius, t+radius
    if not (0 < low and high < HALF):
        raise ValueError("Contact box must stay inside (0,1/2)")
    return interval(low,high), interval(entropy_deficit(low),entropy_deficit(high))


def endpoint_box(radius):
    lo = 1-radius
    if not (HALF < lo and radius > 0):
        raise ValueError("Endpoint radius must lie between zero and 1/2")
    return interval(lo,arb(1)),interval(entropy_deficit(lo),arb(1))


def verify_local(t,s,c,beta,radii):
    """Prove signs in the corner, mixed contact, and interior contact boxes.

    Corner box: [1-e0,1]^2. Mixed box: [1-e1,1] x [t-e1,t+e1].
    Interior box: [t-e2,t+e2]^2. Reflect and transpose by symmetry.
    The returned signs use strict Arb comparisons, never interval midpoints.
    """
    e0,e1,e2 = map(arb,radii)
    q0,a0 = endpoint_box(e0)
    corner_q,corner_a = endpoint_bound(q0,q0,a0,a0,s,c,beta)
    q1,a1 = endpoint_box(e1)
    r1,b1 = regular_box(t,e1)
    if not (r1.lower()+q1.lower()>1):
        raise ValueError("Mixed box crosses MAP branch boundary")
    mixed_q,mixed_a = endpoint_bound(q1,r1,a1,b1,s,c,beta)
    boundary_curv = gap_hessian(r1,arb(1),b1,arb(1),s,c,beta,True,False)
    q2,a2 = regular_box(t,e2)
    interior_qq,interior_qr = gap_hessian(q2,q2,a2,a2,s,c,beta,False)

    def cusp_condition(q_partial,a_partial,radius):
        # h(1-delta)/ln(2) >= delta log(1/radius)/ln(2)
        # uniformly for 0 < delta <= radius.
        eta = -a_partial.upper()
        margin = -q_partial.upper()+eta*(-radius.log())/arb.const_log2()
        return eta > 0 and margin > 0, eta, margin

    return dict(
        corner=cusp_condition(corner_q,corner_a,e0),
        mixed=cusp_condition(mixed_q,mixed_a,e1),
        boundary=(boundary_curv>0,boundary_curv),
        interior=(interior_qq.lower()>interior_qr.abs_upper(),interior_qq,interior_qr),
    )


def verify_local_features(tilt,beta,radii,features):
    """Generic local certificate for the same contacts with a custom majorant.

    The feature callback receives q, r, and their two entropy deficits and
    supports the Jet arithmetic exported by tilt_exact.
    """
    from tilt_exact import Jet

    t = tilt.q0
    one = arb(1)
    e0,e1,e2 = map(arb,radii)

    def gap(q,r,a,b,plus):
        majorant = sum(entry*coef for entry,coef in zip(features(q,r,a,b),beta,strict=True))
        return Jet.promote(majorant)-tilt.kernel(q,r,a,b,plus)

    def cusp(q,r,a,b,radius):
        bound = gap(Jet(q,x=one),r,Jet(a,y=one),b,True)
        eta = -bound.y.upper()
        margin = -bound.x.upper()+eta*(-radius.log())/arb.const_log2()
        return eta>0 and margin>0,eta,margin

    q0,a0 = endpoint_box(e0)
    q1,a1 = endpoint_box(e1)
    r1,b1 = regular_box(t,e1)
    if not (r1.lower()+q1.lower()>1):
        raise ValueError("Mixed box crosses MAP branch boundary")
    q2,a2 = regular_box(t,e2)

    edge = gap(Jet(r1,x=one),one,Jet(b1,x=slope(r1),xx=curvature(r1)),one,True)
    inside = gap(Jet(q2,x=one),Jet(q2,y=one),
                 Jet(a2,x=slope(q2),xx=curvature(q2)),
                 Jet(a2,y=slope(q2),yy=curvature(q2)),False)
    return dict(
        corner=cusp(q0,q0,a0,a0,e0),
        mixed=cusp(q1,r1,a1,b1,e1),
        boundary=(edge.xx>0,edge.xx),
        interior=(inside.xx.lower()>inside.xy.abs_upper(),inside.xx,inside.xy),
    )


def centered_cusp_bound(tilt,beta,features,boxes,radius,centers):
    """Tight cusp check after exact polynomial recentering.

    centers are exact decimal strings or integers; boxes enclose (q,r,a,b).
    Symbolic recentering is valid for the polynomial feature families.
    """
    from collections import defaultdict
    from sympy import Float, Poly, Rational, symbols, sympify
    from tilt_exact import Jet

    variables = symbols("dq dr da db")
    centers = tuple(Rational(x) for x in centers)
    shifted = [variable+center for variable,center in zip(variables,centers)]
    lists = [defaultdict(lambda:arb(0)),defaultdict(lambda:arb(0))]
    for feature, coef in zip(features(*variables),beta,strict=True):
        feature = sympify(feature)
        feature = feature.xreplace({value:Rational(value) for value in feature.atoms(Float)})
        feature = feature.subs(dict(zip(variables,shifted)),simultaneous=True)
        for result, variable in zip(lists,(variables[0],variables[2])):
            for powers, multiplier in Poly(feature, *variables).diff(variable).terms():
                m = arb(int(multiplier.p))/int(multiplier.q)
                result[powers] += coef*m
    offsets = [box-arb(int(center.p))/int(center.q) for box,center in zip(boxes,centers)]
    evaluations = []
    for result in lists:
        val = arb(0)
        for powers, coef in result.items():
            for off, power in zip(offsets,powers):
                if power:
                    coef *= off**power
            val += coef
        evaluations.append(val)

    q,r,a,b = boxes
    k = tilt.kernel(Jet(q,x=arb(1)),r,Jet(a,y=arb(1)),b,True)
    q_partial,a_partial = evaluations[0]-k.x,evaluations[1]-k.y
    eta = -a_partial.upper()
    margin = -q_partial.upper()+eta*(-arb(radius).log())/arb.const_log2()
    return eta>0 and margin>0,eta,margin
