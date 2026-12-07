"""Certify the two nonsingular linear systems for continuation at the midpoint."""
from dataclasses import dataclass
from itertools import combinations

from flint import arb, arb_mat, ctx

from tilt_candidate import simple_candidate
from tilt_exact import Jet, class_base, default_features, deficit, rational

ONE = arb(1)
HALF = ONE / 2


def features(q, r, a, b, mean_a=HALF, mean_b=HALF):
    """Symmetric and antisymmetric continuations with fixed product expectations."""
    u, v = 2*q - 1, 2*r - 1
    mixed2_a, mixed2_b = (a-mean_a)*v**2, (b-mean_b)*u**2
    mixed4_a, mixed4_b = (a-mean_a)*v**4, (b-mean_b)*u**4
    return (
        q*0 + 1, a+b, a*b, u*v, u*v*(a+b),
        mixed2_a+mixed2_b, mixed4_a+mixed4_b, u*v*(a*a+b*b),
        a-b, u*v*(a-b), mixed2_a-mixed2_b, mixed4_a-mixed4_b,
        u*v*(a*a-b*b),
    )



@dataclass(frozen=True)
class OpenTilt:
    small_u: arb
    small_v: arb
    intercept: arb
    power: arb
    entropy_u: arb
    entropy_v: arb
    mean_u: arb
    mean_v: arb
    witness_information: arb
    class_coefficient: arb

    def kernel(self, q, r, a, b, plus):
        base = class_base(q, r, plus, self.class_coefficient)
        exponent = (a-self.mean_u)*self.entropy_u+(b-self.mean_v)*self.entropy_v
        if isinstance(base, Jet) or isinstance(exponent, Jet):
            return (Jet.promote(base).log()*self.power + exponent).exp()
        return base**self.power * exponent.exp()


UNKNOWN = (0, 1, 2, 3, 4, 8, 9, 10)
FIXED = {5: "-0.278811", 6: "-0.002480", 7: "0.059946", 11: "0", 12: "0"}


def open_candidate(alpha, beta, *, class_tilt="0.1", feature_function=features,
                   unknown=UNKNOWN, fixed=FIXED):
    """Enclose the analytic continuation on Arb input intervals in alpha,beta."""
    class_tilt = rational(class_tilt)
    small_u, small_v = ONE-HALF/beta, ONE-HALF/alpha
    mean_u = ONE-beta*(ONE-deficit(small_u))
    mean_v = ONE-alpha*(ONE-deficit(small_v))
    points = ((ONE, ONE, True), (ONE, small_v, True),
              (small_u, ONE, True), (small_u, small_v, False))
    joint = (3*HALF-alpha-beta, alpha-HALF, beta-HALF, HALF)
    product = ((ONE-beta)*(ONE-alpha), (ONE-beta)*alpha, beta*(ONE-alpha), beta*alpha)
    ratios = [(q/m).log() for q,m in zip(joint,product,strict=True)]
    fit = []
    for q,r,plus in points:
        base = class_base(q,r,plus,class_tilt)
        if not base > class_base(q,r,not plus,class_tilt):
            raise ArithmeticError("The expected class does not strictly maximize on witness support")
        fit.append([ONE, base.log(), deficit(q)-mean_u, deficit(r)-mean_v])
    sol = arb_mat(fit).solve(arb_mat([[val] for val in ratios]))
    k,s,c_u,c_v = [sol[i,0] for i in range(4)]
    information = sum(q*lr for q,lr in zip(joint,ratios,strict=True))
    tilt = OpenTilt(small_u,small_v,k,s,c_u,c_v,mean_u,mean_v,information,class_tilt)
    matrix, targets = [], []
    for q,r,plus in points:
        a,b = deficit(q),deficit(r)
        matrix.append(feature_function(q,r,a,b,mean_u,mean_v))
        targets.append(tilt.kernel(q,r,a,b,plus))
    for q,r,plus,is_q in ((ONE,small_v,True,False),(small_u,ONE,True,True),
                          (small_u,small_v,False,True),(small_u,small_v,False,False)):
        if is_q:
            q = Jet(q,x=ONE)
        else:
            r = Jet(r,x=ONE)
        a,b = deficit(q),deficit(r)
        matrix.append(tuple(Jet.promote(f).x for f in feature_function(q,r,a,b,mean_u,mean_v)))
        targets.append(tilt.kernel(q,r,a,b,plus).x)
    fixed_values = {idx:rational(value) for idx,value in fixed.items()}
    rhs = [[target - sum(row[idx]*value for idx,value in fixed_values.items())]
           for row,target in zip(matrix,targets,strict=True)]
    sol = arb_mat([[row[idx] for idx in unknown] for row in matrix]).solve(arb_mat(rhs))
    values = fixed_values | dict(zip(unknown,[sol[i,0] for i in range(len(unknown))],strict=True))
    return tilt, tuple(values[index] for index in range(len(values)))


def setup():
    tilt, beta = simple_candidate()
    q0 = tilt.q0
    points = ((ONE, ONE, True), (ONE, q0, True), (q0, ONE, True), (q0, q0, False))
    tilt_matrix = arb_mat([
        [ONE, class_base(q, r, plus, tilt.class_coefficient).log(),
         deficit(q)-HALF, deficit(r)-HALF]
        for q, r, plus in points
    ])
    feature_values = [features(q, r, deficit(q), deficit(r)) for q, r, _ in points]
    for q, r, axis in ((ONE, q0, 1), (q0, ONE, 0), (q0, q0, 0), (q0, q0, 1)):
        if axis == 0:
            q = Jet(q, x=ONE)
        else:
            r = Jet(r, x=ONE)
        feature_values.append(tuple(Jet.promote(f).x for f in features(q, r, deficit(q), deficit(r))))
    for q, r, _ in points:
        for old, new in zip(default_features(q,r,deficit(q),deficit(r)), features(q,r,deficit(q),deficit(r))[:8], strict=True):
            if not (old-new).contains(0):
                raise ArithmeticError("Symmetric feature continuation changed at midpoint")
    return tilt_matrix, feature_values


if __name__ == "__main__":
    ctx.prec = 192
    tilt_matrix, feature_values = setup()
    tilt_det = tilt_matrix.det()
    if tilt_det.contains(0):
        raise ArithmeticError("Tilt fit determinant includes zero")
    print("Tilt fit determinant:", tilt_det)
    for anti in combinations(range(8,13), 3):
        chosen = (*range(5), *anti)
        determinant = arb_mat([[row[j] for j in chosen] for row in feature_values]).det()
        if not determinant.contains(0):
            print("First certified feature columns:", chosen)
            print("Feature contact determinant:", determinant)
            break
    else:
        raise ArithmeticError("No eight-column contact minor excludes zero")
