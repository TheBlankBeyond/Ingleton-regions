"""Uniform local bounds on subdivided contact rectangles for the off-center certificate."""
from flint import arb

from matched_contact_arb import curvature, endpoint_box, regular_box, slope
from offcenter_candidate import features
from tilt_exact import Jet


ONE = arb(1)


def verify_subdivided(tilt, coefficients, corner, normal, tangent, interior):
    """Prove local cusp and Hessian signs via small posterior-coordinate boxes."""
    q0, r0 = tilt.small_u, tilt.small_v

    def gap(q, r, a, b, plus):
        polynomial = sum(f*c for f,c in zip(features(q,r,a,b),coefficients,strict=True))
        return Jet.promote(polynomial)-tilt.kernel(q,r,a,b,plus)

    def parts(center, radius, count):
        step = radius/count
        return [regular_box(center+(2*i+1-count)*step,step) for i in range(count)]

    def cusp(q,r,a,b,width,axis):
        if not q.lower()+r.lower()>1:
            raise ArithmeticError("Endpoint neighborhood crosses MAP switch")
        if axis == 0:
            result = gap(Jet(q,x=ONE),r,Jet(a,y=ONE),b,True)
        else:
            result = gap(q,Jet(r,x=ONE),a,Jet(b,y=ONE),True)
        eta = -result.y.upper()
        margin = -result.x.upper()+eta*(-width.log())/arb.const_log2()
        return eta>0 and margin>0

    q,a = endpoint_box(corner)
    checks = {"corner_q": cusp(q,q,a,a,corner,0),
              "corner_r": cusp(q,q,a,a,corner,1)}
    end,def_end = endpoint_box(normal)
    for axis, center in ((0,r0),(1,q0)):
        for r,b in parts(center,tangent,64):
            moving = Jet(r,x=ONE)
            moving_entropy = Jet(b,x=slope(r),xx=curvature(r))
            if axis == 0:
                curved = gap(ONE,moving,ONE,moving_entropy,True).xx
                bounded = cusp(end,r,def_end,b,normal,0)
            else:
                curved = gap(moving,ONE,moving_entropy,ONE,True).xx
                bounded = cusp(r,end,b,def_end,normal,1)
            if not (curved>0 and bounded):
                raise ArithmeticError(f"Mixed contact branch {axis} failed at {r}")
        checks[f"mixed_{axis}"] = True

    def axis_vars(p, d, axis):
        if axis == 0:
            return Jet(p,x=ONE),Jet(d,x=slope(p),xx=curvature(p))
        return Jet(p,y=ONE),Jet(d,y=slope(p),yy=curvature(p))

    for q,a in parts(q0,interior,16):
        for r,b in parts(r0,interior,16):
            if not q.upper()+r.upper()<1:
                raise ArithmeticError("Interior neighborhood crosses MAP switch")
            qjet,ajet = axis_vars(q,a,0)
            rjet,bjet = axis_vars(r,b,1)
            result = gap(qjet,rjet,ajet,bjet,False)
            x,y,xy = result.xx.lower(),result.yy.lower(),result.xy.abs_upper()
            if not (x>0 and y>0 and x*y>xy**2):
                raise ArithmeticError(f"Interior Hessian failed at {q,r}")
    checks["interior"] = True
    return checks
