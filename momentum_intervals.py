"""Outward dyadic replay of Algorithm 3, independent of the integer-state checker."""
from fractions import Fraction

PRECISION = 8192
UNIT = 1 << PRECISION


def plus(x, y):
    return x[0] + y[0], x[1] + y[1]


def times(x, q):
    q = Fraction(q)
    u, v = sorted((x[0]*q.numerator, x[1]*q.numerator))
    return u//q.denominator, -(-v//q.denominator)


def minus(x, y):
    return x[0] - y[1], x[1] - y[0]


def sign_pair(x):
    if x[0] >= 0:
        return 0
    if x[1] < 0:
        return 1
    raise ValueError("unresolved query sign")


def square(x):
    a, b = x
    lo = 0 if a <= 0 <= b else min(a*a, b*b)
    return lo//UNIT, -(-max(a*a, b*b)//UNIT)


def verify(data):
    a, b = data["axis"]
    scale = a*a + b*b
    env = tuple(map(Fraction, data["envelope_curvatures"]))
    curvature = [v/(1-v) for v in env]
    n, lam = data["queries"], Fraction(data["lambda"])
    vertical = data.get("vertical_quadratic")
    w = [(UNIT*i, UNIT*i) for i in data["start"]]
    u = w
    count = 0

    for k in range(1, n+1):
        def axis(z):
            return plus(times(z[0], a), times(z[1], b))

        branch = sign_pair(axis(w))
        count += int(branch == 0)
        # Solve along the ridge for a dot x and use p = grad f(x).
        s_x = times(axis(w), 1/(1+curvature[branch]))
        p = [times(s_x, h*curvature[branch]/scale) for h in (a, b)]
        x = [minus(z, t) for z, t in zip(w, p)]
        reflected = [minus(times(t, 2), z) for t, z in zip(x, w)]
        y = [reflected[0], (0, 0) if vertical is None else
             times(reflected[1], Fraction(1, 1+vertical))]
        if k == n:
            break
        new = [plus(z, times(minus(t, h), lam)) for z, t, h in zip(w, y, x)]
        w = [plus(t, times(minus(t, old), Fraction(k, k+3))) for t, old in zip(new, u)]
        u = new
    f = times(square(axis(y)), curvature[sign_pair(axis(y))]/(2*scale))
    g = times(square(y[1]), Fraction(vertical or 0, 2))
    rad = sum(z*z for z in data["start"])
    ratio = times(plus(f, g), (8+(n*n+7*n-8)*lam)/(2*rad))
    lo, hi = map(Fraction, data["ratio_interval"])
    if not (count == data["nonnegative_branches"] and
            1 < lo < Fraction(ratio[0], UNIT) <= Fraction(ratio[1], UNIT) < hi):
        raise ValueError("dyadic enclosure failed")
    return count
