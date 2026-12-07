"""Uniform Arb contact-neighborhood checks for unequal posterior marginals.

The continuation must enforce four values and four tangencies exactly. This
module proves signs near those exact contacts, for point or parameter-box inputs.
"""
from flint import arb

from matched_contact_arb import curvature, endpoint_box, regular_box, slope
from tilt_exact import Jet


ONE = arb(1)


def verify_open_local(tilt, beta, radii, features, contact_q, contact_r):
    """Check neighborhoods of (1,1), (1,r0), (q0,1), and (q0,r0).

    radii are in this order. The last neighborhood is a square, and the two
    mixed neighborhoods are separate because the tilt need not be symmetric.
    The feature callback takes q,r,a,b and supports Jet expressions.
    contact_q and contact_r, like the other inputs, are Arb enclosures.
    """
    corner_radius, first_edge_radius, second_edge_radius, center_radius = map(arb, radii)
    if not tilt.class_coefficient>=0:
        raise ArithmeticError("The MAP branch rule requires nonnegative class tilt")

    def gap(q, r, a, b, plus):
        value = sum(f*c for f,c in zip(features(q,r,a,b),beta,strict=True))
        return Jet.promote(value)-tilt.kernel(q,r,a,b,plus)

    def endpoint(q,r,a,b,radius,axis):
        if not q.lower()+r.lower()>1:
            raise ArithmeticError("An endpoint box reaches the other MAP branch")
        if axis==0:
            result = gap(Jet(q,x=ONE),r,Jet(a,y=ONE),b,True)
        else:
            result = gap(q,Jet(r,x=ONE),a,Jet(b,y=ONE),True)
        eta = -result.y.upper()
        margin = -result.x.upper()+eta*(-radius.log())/arb.const_log2()
        return eta>0 and margin>0,eta,margin

    q_corner,a_corner = endpoint_box(corner_radius)
    r_corner,b_corner = q_corner,a_corner

    q_first,a_first = endpoint_box(first_edge_radius)
    r_first,b_first = regular_box(contact_r,first_edge_radius)
    first_edge = gap(ONE,Jet(r_first,x=ONE),ONE,
                     Jet(b_first,x=slope(r_first),xx=curvature(r_first)),True)

    q_second,a_second = regular_box(contact_q,second_edge_radius)
    r_second,b_second = endpoint_box(second_edge_radius)
    second_edge = gap(Jet(q_second,x=ONE),ONE,
                      Jet(a_second,x=slope(q_second),xx=curvature(q_second)),ONE,True)

    q_center,a_center = regular_box(contact_q,center_radius)
    r_center,b_center = regular_box(contact_r,center_radius)
    if not q_center.upper()+r_center.upper()<1:
        raise ArithmeticError("The interior box reaches the other MAP branch")
    center = gap(Jet(q_center,x=ONE),Jet(r_center,y=ONE),
                 Jet(a_center,x=slope(q_center),xx=curvature(q_center)),
                 Jet(b_center,y=slope(r_center),yy=curvature(r_center)),False)
    diagonal_x,diagonal_y = center.xx.lower(),center.yy.lower()
    off_diagonal = center.xy.abs_upper()
    determinant_lower = diagonal_x*diagonal_y-off_diagonal**2

    return {
        "corner_q":endpoint(q_corner,r_corner,a_corner,b_corner,corner_radius,0),
        "corner_r":endpoint(q_corner,r_corner,a_corner,b_corner,corner_radius,1),
        "first_edge_cusp":endpoint(q_first,r_first,a_first,b_first,first_edge_radius,0),
        "first_edge_curvature":(first_edge.xx>0,first_edge.xx),
        "second_edge_cusp":endpoint(q_second,r_second,a_second,b_second,second_edge_radius,1),
        "second_edge_curvature":(second_edge.xx>0,second_edge.xx),
        "interior":(diagonal_x>0 and diagonal_y>0 and determinant_lower>0,
                    diagonal_x,diagonal_y,off_diagonal,determinant_lower),
    }


if __name__=="__main__":
    from flint import ctx
    from tilt_candidate import simple_candidate
    from tilt_exact import default_features

    ctx.prec = 160
    tilt,beta = simple_candidate()
    result = verify_open_local(tilt,beta,("0.0005","0.005","0.005","0.005"),
                               default_features,tilt.q0,tilt.q0)
    if not all(item[0] for item in result.values()):
        raise ArithmeticError(f"Local midpoint self-check failed: {result}")
    print("Open local midpoint self-check:",result)
