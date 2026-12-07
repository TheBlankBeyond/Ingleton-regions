"""Exact contact continuation at alpha=4/5, beta=3/5 and class tilt 2."""
from flint import arb, ctx

from open_positive_rank import open_candidate
from tilt_exact import rational


def features(q, r, a, b, mean_a=None, mean_b=None):
    u, v = 2*q-1, 2*r-1
    return (
        1+q*0, a, b, a*b, u*v, u*a*v, u*v*b, u*a*a*v, u*v*b*b,
        u**3*v, u*v**3, u**3*a*v, u*v**3*b,
    )


UNKNOWN = (0, 1, 2, 3, 4, 7, 8, 9)
FIXED = {5: '2.332942087757', 6: '1.579417184782', 10: '-1.200046104326',
         11: '1.092223622828', 12: '0.681296211187'}


def offcenter_candidate(alpha=None, beta=None):
    """Return the matched tilt and coefficients at a point or Arb parameter box."""
    if alpha is None:
        alpha = rational("0.8")
    if beta is None:
        beta = rational("0.6")
    return open_candidate(alpha,beta,class_tilt="2",feature_function=features,
                          unknown=UNKNOWN,fixed=FIXED)


if __name__ == "__main__":
    from open_local import verify_open_local

    ctx.prec = 160
    tilt, coefficients = offcenter_candidate()
    print("Off-center tilt:", tilt)
    print("Off-center coefficients:", coefficients)
    for radius_set in (
         ("0.0005","0.005","0.005","0.005"),
         ("0.0005","0.002","0.002","0.002"),
         ("0.0002","0.001","0.001","0.001"),
         ("0.0001","0.0005","0.0005","0.0005"),
         ("0.0002","0.0001","0.0001","0.0004"),
    ):
        radii = tuple(map(rational,radius_set))
        proof = verify_open_local(tilt,coefficients,radii,features,tilt.small_u,tilt.small_v)
        print(radius_set,{key:value[0] for key,value in proof.items()})
        if all(check[0] for check in proof.values()):
            print("Local neighborhoods verified.")
            break
    else:
        raise ArithmeticError("No proposed local radius tuple passed")
