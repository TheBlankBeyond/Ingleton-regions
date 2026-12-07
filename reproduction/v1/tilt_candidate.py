"""Exact contacts for the candidate class-tilted midpoint majorant."""
from flint import arb, ctx
from tilt_exact import Jet, construct_tilt, default_features, deficit, solve_contacts
from tilt_features import features


def posterior_features(q, r, a, b):
    return features(2 * q - 1, 2 * r - 1, a, b)


FIXED = dict(enumerate((
    "0.86309912", "0.81188745", "1.88029825", "3", "-3", "-3",
    "2.25058739", "-0.14725339", "-0.67261442", "-3", "2.39247314",
    "-2.16756273", "3", "2.61637252", "-3", "-0.04191792",
), start=5))


def candidate():
    tilt = construct_tilt("0.1")
    return tilt, solve_contacts(tilt, FIXED, posterior_features)


def simple_candidate():
    tilt = construct_tilt("0.1")
    fixed = {5: "-0.278811", 6: "-0.002480", 7: "0.059946"}
    return tilt, solve_contacts(tilt, fixed)


def stronger_candidate():
    tilt = construct_tilt("0.1")
    fixed = {5: "-0.268029", 6: "0.005325", 7: "0.060981"}
    return tilt, solve_contacts(tilt, fixed)


def gap(tilt, coefficients, q, r, a, b, plus):
    evaluate = default_features if len(coefficients) == 8 else posterior_features
    return (
        sum(feature * coefficient for feature, coefficient in zip(
            evaluate(q, r, a, b), coefficients, strict=True))
        - tilt.kernel(q, r, a, b, plus)
    )


def local_signs(tilt, coefficients):
    one = arb(1)
    q0 = tilt.q0
    edge = [
        gap(tilt, coefficients, one, r, Jet(one, x=one), deficit(r), True).x
        for r in (one, q0)
    ]
    q = Jet(q0, x=one)
    r = Jet(q0, y=one)
    interior_gap = gap(tilt, coefficients, q, r, deficit(q), deficit(r), False)
    tangential = gap(tilt, coefficients, q, one, deficit(q), one, True)
    return edge, tangential.xx, interior_gap.xx + interior_gap.xy, interior_gap.xx - interior_gap.xy


if __name__ == "__main__":
    ctx.prec = 192
    tilt, coefficients = candidate()
    print("Solved coefficients:", *coefficients[:5], sep="\n")
    edge, tangent, eigen_sum, eigen_difference = local_signs(tilt, coefficients)
    print("Edge derivatives:", *edge)
    print("Tangential curvature:", tangent)
    print("Interior Hessian eigenvalues:", eigen_sum, eigen_difference)
    if not all(derivative < 0 for derivative in edge):
        raise ArithmeticError("At least one cusp slope is not certified negative")
    if not all(second_derivative > 0 for second_derivative in (tangent, eigen_sum, eigen_difference)):
        raise ArithmeticError("At least one required curvature is not certified positive")
