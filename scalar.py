"""Integer polynomial identities used in the scalar constant-relaxation proof."""

from fractions import Fraction as Q
from arithmetic import require


def add(p, q):
    out = p.copy()
    for key, v in q.items():
        out[key] = out.get(key, 0) + v
        if not out[key]:
            del out[key]
    return out


def neg(p):
    return {k: -v for k, v in p.items()}


def prod(p, q):
    out = {}
    for a, x in p.items():
        for b, y in q.items():
            key = tuple(i + j for i, j in zip(a, b))
            out = add(out, {key: x * y})
    return out


def check(data):
    a, b, lam = ({(1, 0, 0): 1}, {(0, 1, 0): 1}, {(0, 0, 1): 1})
    one = {(0, 0, 0): 1}
    # 1+lam+A+B <= (1+lam)(1+A)^2(1+B).
    rhs = prod(prod(prod(add(one, lam), add(one, a)), add(one, a)), add(one, b))
    diff = add(rhs, neg(add(add(one, lam), add(a, b))))
    require(
        diff == {tuple(s[:3]): s[3] for s in data["coefficients"]},
        "crossing certificate coefficients",
    )
    require(all(x > 0 for x in diff.values()), "coefficient positivity")
    # (lambda-1)^2(1+lambda)-1 = lambda (lambda^2-lambda-1).
    lm = add(lam, neg(one))
    require(
        add(prod(prod(lm, lm), add(one, lam)), neg(one))
        == prod(lam, add(add(prod(lam, lam), neg(lam)), neg(one))),
        "golden endpoint",
    )
    # The worst sign of 1-a+ell*b over b in [2a-1,0], ell in [0,2],
    # occurs at ell=2,b=2a-1. The resulting affine margin has the listed endpoints.
    require(
        [1 - Q(x) + 2 * (2 * Q(x) - 1) for x in data["negative_branch_a"]]
        == [Q(0), Q(1, 2)],
        "derivative endpoints",
    )
    return len(diff)
