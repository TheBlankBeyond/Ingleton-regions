"""Certify the exact positive boundary at, or near, alpha=4/5 and beta=3/5."""
from argparse import ArgumentParser

from flint import arb, ctx

from offcenter_candidate import offcenter_candidate
from offcenter_power2 import expand_asym13, verify_asymmetric
from offcenter_local import verify_subdivided
from tilt_exact import rational


def certify(radius_bits=None):
    ctx.prec = 160
    alpha, beta = rational("0.8"), rational("0.6")
    if radius_bits is not None:
        radius = arb(1)/2**radius_bits
        alpha, beta = ((a-radius).union(a+radius) for a in (alpha,beta))
    tilt, coefficients = offcenter_candidate(alpha,beta)
    q0,r0 = tilt.small_u,tilt.small_v
    radii = tuple(map(rational, ("0.0002","0.0001","0.005","0.003")))
    local = verify_subdivided(tilt,coefficients,*radii)
    if not all(local.values()):
        raise ArithmeticError(f"Local certificate failed: {local}")
    print("Certified local neighborhoods:",local,flush=True)
    counts, deepest = verify_asymmetric(
        s=tilt.power, d=tilt.class_coefficient, c_left=tilt.entropy_u,
        c_right=tilt.entropy_v, m_left=tilt.mean_u, m_right=tilt.mean_v,
        terms=expand_asym13(coefficients), q_contact=q0, r_contact=r0,
        radii=radii, local_passed=True, max_depth=25)
    print("Certified global majorant:",counts,"maximum dyadic level",deepest,flush=True)
    print("Witness mutual information across parameter box:",tilt.witness_information,flush=True)
    print("Witness mutual information at center:",offcenter_candidate()[0].witness_information,flush=True)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--radius-bits", type=int, default=40)
    certify(parser.parse_args().radius_bits)
