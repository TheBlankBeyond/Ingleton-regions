"""Certify the unrestricted formula uniformly on a positive-branch parameter box."""
from argparse import ArgumentParser
from functools import partial

from flint import arb, ctx

from open_global import expand_features, verify_asymmetric
from open_local import verify_open_local
from open_positive_rank import features, open_candidate
from tilt_exact import midpoint_root, rational


def certify(radius_bits):
    ctx.prec = 160
    center = 1 - midpoint_root()
    radius = arb(1) / (2**radius_bits)
    parameter_box = (center-radius).union(center+radius)
    if not (parameter_box > arb(1)/2 and parameter_box < 3*arb(1)/4
            and parameter_box**2 < arb(1)/2):
        raise ArithmeticError("Parameter square not certified inside the positive branch")
    tilt, coefficients = open_candidate(parameter_box, parameter_box)
    q0, r0 = tilt.small_u, tilt.small_v
    feature_function = partial(features, mean_a=tilt.mean_u, mean_b=tilt.mean_v)
    corner, mixed, interior = tuple(map(rational, ("0.0005", "0.005", "0.005")))
    local = verify_open_local(tilt, coefficients, (corner, mixed, mixed, interior),
                              feature_function, q0, r0)
    if not all(check[0] for check in local.values()):
        raise ArithmeticError(f"Local parameter box failed: {local}")
    print(f"Local parameter box passes for radius 2^-{radius_bits}: {local}", flush=True)
    counts, deepest = verify_asymmetric(
        s=tilt.power, d=tilt.class_coefficient, c_left=tilt.entropy_u,
        c_right=tilt.entropy_v, m_left=tilt.mean_u, m_right=tilt.mean_v,
        terms=expand_features(coefficients, tilt.mean_u, tilt.mean_v),
        q_contact=q0, r_contact=r0, radii=(corner, mixed, interior),
        local_passed=True, max_depth=20)
    print("Global parameter box passes:", counts, "maximum dyadic level", deepest, flush=True)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--radius-bits", type=int, default=35)
    certify(parser.parse_args().radius_bits)
