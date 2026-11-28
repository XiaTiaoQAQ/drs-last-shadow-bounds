"""Replay the two-dimensional Algorithm 3 counterexample with integers only."""
import json
from fractions import Fraction
from math import lcm
from pathlib import Path


def evaluate(data):
    a, b = data["axis"]
    r, s = map(Fraction, data["envelope_curvatures"])
    lam = Fraction(data["lambda"])
    n = data["queries"]
    wx, wy = data["start"]
    radius2 = wx*wx + wy*wy
    if not (n >= 1 and a*a+b*b and radius2 and 0 < lam <= 1 and
            0 <= r <= Fraction(1, 2) and 0 <= s <= Fraction(1, 2)):
        raise ValueError("invalid normalized counterexample")
    coeff = lcm(r.denominator, s.denominator)
    p, q = int(coeff*r), int(coeff*s)
    basis = (a*a+b*b)*coeff
    # The indicator is the limiting case with identically zero vertical shadow.
    penalty = data.get("vertical_quadratic")
    if penalty is not None and (type(penalty) is not int or penalty < 0):
        raise ValueError("vertical quadratic must have nonnegative integer curvature")
    factor = 1 if penalty is None else 1+penalty
    shadow_den = factor*basis
    step_den = shadow_den*lam.denominator
    ux, uy, den = wx, wy, 1
    branch_count = 0
    for k in range(1, n+1):
        projection = a*wx+b*wy
        branch_count += int(projection >= 0)
        scaled = (p if projection >= 0 else q)*projection
        px, py = a*scaled, b*scaled
        last_x = factor*(basis*wx-2*px)
        last_y = 0 if penalty is None else basis*wy-2*py
        if k == n:
            break
        # D = x-y, in units of 1/(shadow_den*den).
        vx = step_den*wx-lam.numerator*factor*px
        vy = step_den*wy-lam.numerator*(factor*(basis*wy-py)-last_y)
        wx, wy = ((2*k+3)*vx-k*step_den*ux, (2*k+3)*vy-k*step_den*uy)
        ux, uy = (k+3)*vx, (k+3)*vy
        den *= (k+3)*step_den
    s_last = a*last_x+b*last_y
    c = r if s_last >= 0 else s
    numerator = c/(1-c)*s_last**2/(a*a+b*b) + (penalty or 0)*last_y**2
    gap = numerator/(2*(shadow_den*den)**2)
    bound = 2*radius2/(8+(n*n+7*n-8)*lam)
    return gap/bound, gap, branch_count


def check(data):
    ratio, gap, count = evaluate(data)
    lo, hi = map(Fraction, data["ratio_interval"])
    if not 1 < lo < ratio < hi or count != data["nonnegative_branches"]:
        raise ValueError("terminal ratio or branch count")
    return ratio, gap


if __name__ == "__main__":
    path = Path(__file__).resolve().parent / "certificates/momentum-counterexample.json"
    data = json.loads(path.read_text())
    check(data)
    print("Algorithm 3 exact counterexample:", data["queries"], "queries, ratio in", data["ratio_interval"])
