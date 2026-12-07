"""Enclose the midpoint witness tilt and exact contact-coefficient solution."""
from dataclasses import dataclass
from fractions import Fraction

from flint import arb, arb_mat, ctx


def rational(value):
    """Convert an integer or decimal string using its exact rational value."""
    value = Fraction(value)
    return arb(value.numerator) / value.denominator


@dataclass(frozen=True)
class Jet:
    """Value and first and second derivatives in two variables."""

    value: arb
    x: arb = arb(0)
    y: arb = arb(0)
    xx: arb = arb(0)
    xy: arb = arb(0)
    yy: arb = arb(0)

    @staticmethod
    def promote(value):
        return value if isinstance(value, Jet) else Jet(arb(value))

    def __add__(self, other):
        other = self.promote(other)
        return Jet(*(u + v for u, v in zip(self.components(), other.components())))

    __radd__ = __add__

    def __neg__(self):
        return Jet(*(-value for value in self.components()))

    def __sub__(self, other):
        return self + -self.promote(other)

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        other = self.promote(other)
        return Jet(
            self.value * other.value,
            self.x * other.value + self.value * other.x,
            self.y * other.value + self.value * other.y,
            self.xx * other.value + 2 * self.x * other.x + self.value * other.xx,
            self.xy * other.value + self.x * other.y + self.y * other.x + self.value * other.xy,
            self.yy * other.value + 2 * self.y * other.y + self.value * other.yy,
        )

    __rmul__ = __mul__

    def __pow__(self, exponent):
        if isinstance(exponent, int) and exponent >= 0:
            result = Jet(arb(1))
            for _ in range(exponent):
                result = result * self
            return result
        return (self.log() * exponent).exp()

    def components(self):
        return self.value, self.x, self.y, self.xx, self.xy, self.yy

    def compose(self, value, first, second):
        return Jet(
            value,
            first * self.x,
            first * self.y,
            second * self.x**2 + first * self.xx,
            second * self.x * self.y + first * self.xy,
            second * self.y**2 + first * self.yy,
        )

    def log(self):
        inverse = 1 / self.value
        return self.compose(self.value.log(), inverse, -inverse**2)

    def exp(self):
        exponential = self.value.exp()
        return self.compose(exponential, exponential, exponential)


def binary_entropy(q):
    if isinstance(q, Jet):
        return -q * q.log() - (1 - q) * (1 - q).log()
    if q == 0 or q == 1:
        return arb(0)
    return -q * q.log() - (1 - q) * (1 - q).log()


def deficit(q):
    return 1 - binary_entropy(q) * (1 / arb(2).log())


def default_features(q, r, a, b):
    """Evaluate the original eight features, with entropy inputs separable."""
    u, v = 2 * q - 1, 2 * r - 1
    return (
        q * 0 + 1,
        a + b,
        a * b,
        u * v,
        u * v * (a + b),
        (a - 0.5) * v**2 + (b - 0.5) * u**2,
        (a - 0.5) * v**4 + (b - 0.5) * u**4,
        u * v * (a**2 + b**2),
    )


def midpoint_root():
    """Enclose the unique root by exact dyadic bisection with certified signs."""
    lower, upper = arb(1) / 4, arb(1) / 2
    entropy_target = arb(2).log() / 2

    def residual(p):
        return binary_entropy(p) - binary_entropy(2 * p) / 2 - entropy_target

    if not residual(lower) < 0 or not residual(upper) > 0:
        raise ArithmeticError("Initial bracket has no certified opposite signs")
    for _ in range(ctx.prec - 16):
        middle = (lower + upper) / 2
        sign = residual(middle)
        if sign > 0:
            upper = middle
        elif sign < 0:
            lower = middle
        else:
            break
    return lower.union(upper)


def class_base(q, r, plus, class_coefficient):
    if class_coefficient == 0:
        return (q * r if plus else (1 - q) * (1 - r)) * 2
    if plus:
        base = q * r * 2
        exponent = (2 * q - 1) * (1 - q) + (2 * r - 1) * (1 - r)
    else:
        base = (1 - q) * (1 - r) * 2
        exponent = -(2 * q - 1) * q - (2 * r - 1) * r
    return base * (exponent * class_coefficient).exp()


@dataclass(frozen=True)
class Tilt:
    p: arb
    q0: arb
    intercept: arb
    power: arb
    entropy_coefficient: arb
    witness_information: arb
    class_coefficient: arb

    def kernel(self, q, r, a, b, plus):
        base = class_base(q, r, plus, self.class_coefficient)
        if isinstance(base, Jet) or isinstance(a, Jet) or isinstance(b, Jet):
            return (Jet.promote(base).log() * self.power
                    + (Jet.promote(a) + b - 1) * self.entropy_coefficient).exp()
        # The positive power extends continuously to zero.
        return base**self.power * ((a + b - 1) * self.entropy_coefficient).exp()


def construct_tilt(class_tilt="0"):
    class_coefficient = rational(class_tilt)
    p = midpoint_root()
    one = arb(1)
    half = one / 2
    q0 = (half - p) / (1 - p)
    points = ((one, one, True), (q0, one, True), (q0, q0, False))
    joint = (2 * p - half, half - p, half)
    product = (p**2, p * (1 - p), (1 - p)**2)
    ratios = [(mass / independent).log() for mass, independent in zip(joint, product)]
    rows = []
    for q, r, plus in points:
        base = class_base(q, r, plus, class_coefficient)
        if not base > class_base(q, r, not plus, class_coefficient):
            raise ArithmeticError("Could not certify active class at contact")
        rows.append([one, base.log(), deficit(q) + deficit(r) - 1])
    solution = arb_mat(rows).solve(arb_mat([[value] for value in ratios]))
    intercept, power, coefficient = (solution[index, 0] for index in range(3))
    if not (power > 0 and power < 1):
        raise ArithmeticError("Tilt power is not certified in (0, 1)")
    information = joint[0] * ratios[0] + 2 * joint[1] * ratios[1] + joint[2] * ratios[2]
    if not (intercept - information).contains(0):
        raise ArithmeticError("Tilt intercept and witness information do not overlap")
    return Tilt(p, q0, intercept, power, coefficient, information, class_coefficient)


def contact_system(tilt, features=default_features):
    """Get three value and two first-derivative contact equations."""
    one = arb(1)
    q0 = tilt.q0
    rows, targets = [], []
    for q, r, plus in ((one, one, True), (q0, one, True), (q0, q0, False)):
        a, b = deficit(q), deficit(r)
        rows.append(list(features(q, r, a, b)))
        targets.append(tilt.kernel(q, r, a, b, plus))

    q = Jet(q0, x=one)
    for r, plus in ((one, True), (q0, False)):
        a, b = deficit(q), deficit(r)
        rows.append([Jet.promote(f).x for f in features(q, r, a, b)])
        targets.append(tilt.kernel(q, r, a, b, plus).x)
    return rows, targets


def solve_contacts(tilt, fixed, features=default_features):
    """Fix rational coefficients by index and rigorously solve for the other five."""
    rows, targets = contact_system(tilt, features)
    size = len(rows[0])
    if not set(fixed) <= set(range(size)):
        raise ValueError("Unknown feature index")
    unknown = [index for index in range(size) if index not in fixed]
    if len(unknown) != 5:
        raise ValueError("Exactly five coefficients must be left unknown")
    coefficients = {index: rational(value) for index, value in fixed.items()}
    matrix = [[row[index] for index in unknown] for row in rows]
    rhs = [
        [target - sum(row[index] * value for index, value in coefficients.items())]
        for row, target in zip(rows, targets)
    ]
    numerical_enclosure = arb_mat(matrix).solve(arb_mat(rhs))
    coefficients.update({index: numerical_enclosure[i, 0] for i, index in enumerate(unknown)})
    ordered = tuple(coefficients[index] for index in range(size))
    if any(not (sum(a * b for a, b in zip(row, ordered)) - target).contains(0)
           for row, target in zip(rows, targets)):
        raise ArithmeticError("At least one checked contact residual excludes zero")
    return ordered


if __name__ == "__main__":
    ctx.prec = 192
    tilt = construct_tilt()
    print(tilt)
    coefficients = solve_contacts(tilt, {5: "-0.29061408", 6: "0.00245959", 7: "0.04403876"})
    print("Contact coefficients:", *coefficients, sep="\n")
