"""Run all contact and global Arb obligations for the exact midpoint."""
from flint import ctx
from tilt_candidate import simple_candidate
from tilt_exact import default_features
from matched_contact_arb import verify_local_features
from tilt_global import verify_square

if __name__ == "__main__":
    ctx.prec=160
    tilt, beta=simple_candidate()
    radii=("0.0005","0.005","0.005")
    local=verify_local_features(tilt,beta,radii,default_features)
    if not all(check[0] for check in local.values()):
        raise ArithmeticError(f"Failed contact neighborhood: {local}")
    print("Local obligations pass:",local,flush=True)
    verify_square(tilt,beta,radii)
    print("Certified exact midpoint value:",tilt.witness_information)
