"""Certify staircase anchor Hessian inertias with outward rational arithmetic."""

from dataclasses import dataclass
from math import factorial


SCALE = 10**50


def ceildiv(a, b):
    return -((-a) // b)


@dataclass(frozen=True)
class Interval:
    lo: int
    hi: int

    @staticmethod
    def ratio(a, b=1):
        return Interval(a * SCALE // b, ceildiv(a * SCALE, b))

    def __add__(self, other):
        return Interval(self.lo + other.lo, self.hi + other.hi)

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + (-other)

    def __mul__(self, other):
        products = [a * b for a in (self.lo, self.hi)
                    for b in (other.lo, other.hi)]
        return Interval(min(products) // SCALE, ceildiv(max(products), SCALE))

    def __truediv__(self, other):
        assert other.lo > 0 or other.hi < 0
        reciprocal = Interval(SCALE**2 // other.hi, ceildiv(SCALE**2, other.lo))
        return self * reciprocal

    def sign(self):
        assert self.lo > 0 or self.hi < 0
        return 1 if self.lo > 0 else -1


ZERO = Interval.ratio(0)
ONE = Interval.ratio(1)
HALF = Interval.ratio(1, 2)


def arctan_reciprocal(denominator):
    """Alternating series with its first omitted term as the remainder bound."""
    partial = ZERO
    for k in range(50):
        partial += Interval.ratio((-1)**k, (2*k+1)*denominator**(2*k+1))
    remainder = Interval.ratio(1, 101 * denominator**101)
    return Interval(partial.lo, partial.hi + remainder.hi)


PI = Interval.ratio(16) * arctan_reciprocal(5) - (
    Interval.ratio(4) * arctan_reciprocal(239))


def trig(angle, parity):
    """The power series through degree 2*29+parity, with a Taylor remainder."""
    assert angle.lo >= 0 and angle.hi <= 2 * SCALE
    polynomial = ZERO
    square = angle * angle
    for k in reversed(range(30)):
        polynomial = polynomial * square + Interval.ratio(
            (-1)**k, factorial(2*k+parity))
    if parity:
        polynomial *= angle
    degree = 58 + parity
    remainder = Interval.ratio(2**(degree+1), factorial(degree+1))
    return Interval(polynomial.lo - remainder.hi, polynomial.hi + remainder.hi)


def anchor(n, square):
    """Return the mass and mask of a trigonometric stationary anchor."""
    denominator = 2*n + square
    rows, cols = n + 1, n + square
    delta = PI * Interval.ratio(1, denominator)
    angles = [delta * Interval.ratio(i) for i in range(rows)]
    midpoints = [delta * Interval.ratio(2*j+1, 2) for j in range(n)]
    sin_rows = [trig(x, 1) for x in angles]
    cos_rows = [trig(x, 0) for x in angles]
    sin_cols = [trig(x, 1) for x in midpoints]
    cos_cols = [trig(x, 0) for x in midpoints]
    row_masses = [Interval.ratio(2, denominator) for _ in range(rows)]
    col_masses = [Interval.ratio(2, denominator) for _ in range(cols)]
    row_masses[0] = Interval.ratio(1, denominator)
    if square:
        col_masses[-1] = Interval.ratio(1, denominator)
        sin_cols.append(ONE)
        cos_cols.append(ZERO)
    else:
        row_masses[-1] = Interval.ratio(1, denominator)
    k = trig(delta * HALF, 1) * Interval.ratio(denominator)
    mask = {(i, j): int(j < i) for i in range(rows) for j in range(cols)}
    mass = {}
    for i, j in mask:
        weight = sin_rows[i]*cos_cols[j] if mask[i, j] else cos_rows[i]*sin_cols[j]
        mass[i, j] = row_masses[i]*col_masses[j]*k*weight
        assert mass[i, j].sign() == 1
    return row_masses, col_masses, mask, mass


def hessian(n, square):
    row, col, state, w = anchor(n, square)
    row_state = {}
    col_state = {}
    for (i, j), mass in w.items():
        a = state[i, j]
        row_state[i, a] = row_state.get((i, a), ZERO) + mass
        col_state[j, a] = col_state.get((j, a), ZERO) + mass
    result = []
    for i, j in w:
        entries = []
        for m, n in w:
            curvature = ONE/w[i, j] if (i, j) == (m, n) else ZERO
            a, b = state[i, j], state[m, n]
            if i == m:
                curvature -= HALF/row[i]
                if a == b:
                    curvature -= HALF/row_state[i, a]
            if j == n:
                curvature -= HALF/col[j]
                if a == b:
                    curvature -= HALF/col_state[j, a]
            entries.append(curvature)
        result.append(entries)
    return result


def pivots(matrix):
    """Enclose diagonal pivots via repeated symmetric Schur complements."""
    size = len(matrix)
    for k in range(size):
        pivot = matrix[k][k]
        pivot.sign()
        yield pivot
        for i in range(k+1, size):
            for j in range(i, size):
                entry = matrix[i][j] - matrix[i][k]*matrix[j][k]/pivot
                matrix[i][j] = matrix[j][i] = entry


def main():
    cases = [(2, True, 5), (3, False, 6), (3, True, 7)]
    for n, square, expected in cases:
        certified = list(pivots(hessian(n, square)))
        signs = [pivot.sign() for pivot in certified]
        assert signs.count(-1) == expected
        print((n+1, n+square), ''.join('+' if sign == 1 else '-' for sign in signs))
        margin = min(min(abs(pivot.lo), abs(pivot.hi)) for pivot in certified)
        print(f"Minimum certified pivot magnitude exceeds {margin * 1000 // SCALE}/1000.")


if __name__ == "__main__":
    main()
