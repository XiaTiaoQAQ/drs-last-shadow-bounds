"""Second implementation: point evaluations in Q(sqrt(2)) and Bernstein interpolation.
No imports from the construction, the solver or the first verifier.
"""

from fractions import Fraction as F
from math import comb
import json
from pathlib import Path

# An element is a pair of rational coefficients. All divisions in the
# interpolation matrix are rational, and LDL only divides nonzero field elements.
O = (F(0), F(0))
I = (F(1), F(0))
S = (F(0), F(1))


def num(x):
    if isinstance(x, list):
        a, b, d = x
        return F(a, d), F(b, d)
    return F(x), F(0)


def add(x, y):
    return x[0] + y[0], x[1] + y[1]


def neg(x):
    return -x[0], -x[1]


def sub(x, y):
    return add(x, neg(y))


def mul(x, y):
    return x[0] * y[0] + 2 * x[1] * y[1], x[0] * y[1] + x[1] * y[0]


def scale(x, a):
    return x[0] * a, x[1] * a


def inv(x):
    d = x[0] ** 2 - 2 * x[1] ** 2
    return x[0] / d, -x[1] / d


def sign(x):
    a, b = x
    if a * b >= 0:
        return int(a + b > 0) - int(a + b < 0)
    return (1 if a * a > 2 * b * b else -1) * (1 if a > 0 else -1)


def ok(condition, message):
    if not condition:
        raise ValueError(message)


def pd(G):
    a = [r[:] for r in G]
    for k in range(len(a)):
        ok(sign(a[k][k]) > 0, "nonpositive pivot")
        for i in range(k + 1, len(a)):
            f = mul(a[i][k], inv(a[k][k]))
            for j in range(k + 1, len(a)):
                a[i][j] = sub(a[i][j], mul(f, a[k][j]))


def evaluate(data, t):
    alpha, delta, eps = (
        F(data[name]) for name in ("alpha", "delta", "endpoint_coefficient")
    )
    G = [[None] * 11 for _ in range(11)]
    j = 0
    for i in range(11):
        for k in range(i, 11):
            G[i][k] = G[k][i] = add(
                num(data["gram_base"][j]), scale(num(data["gram_linear"][j]), t)
            )
            j += 1
    ok(G[0][0] == I, "radius")

    def inner(u, v):
        z = O
        for i, a in u.items():
            for j, b in v.items():
                if i // 11 == j // 11:
                    z = add(z, mul(mul(a, b), G[i % 11][j % 11]))
        return z

    def vm(k, u):
        return {i: mul(k, v) for i, v in u.items()}

    def vs(u, v):
        return {i: sub(u.get(i, O), v.get(i, O)) for i in u.keys() | v.keys()}

    def va(u, v):
        return vs(u, vm(num(-1), v))

    def shift(u, offset):
        return {i + offset: v for i, v in u.items()}

    # Each spatial site has eleven Gram coordinates. Site labels do not wrap here.
    rho = add(I, S)
    a0 = inv(mul(rho, rho))
    e = {0: I}
    v = {11: neg(a0)}
    start = [e, {1: I, 13: I}, {3: I, 15: I}, v]
    W = start[:-1] + [vm(num(1 + alpha * t), v)]
    D = [vm(inv(h), vs(W[i], W[i + 1])) for i, h in enumerate((S, num(2), S))] + [
        vm(num(1 + delta * t), v)
    ]
    shape = [{5: I, 17: I}, {7: I, 19: I}, {9: I, 21: I}, vm(num(eps * t), v)]
    Y = [vs(vs(w, vm(num(t), p)), d) for w, p, d in zip(W, shape, D)]
    Q = [vs(d, vm(num(t), p)) for d, p in zip(D, shape)]
    Z = [vs(w, vm(num(1 + t), p)) for w, p in zip(W, shape)]
    A = list(map(num, data["first_heights_scaled"])) + [scale(mul(a0, a0), eps * t / 2)]
    # Compute the constant second heights directly from the base Gram.
    baseG = [[None] * 11 for _ in range(11)]
    k = 0
    for i in range(11):
        for j in range(i, 11):
            baseG[i][j] = baseG[j][i] = num(data["gram_base"][k])
            k += 1
    original = G
    G = baseG
    d0 = [
        vm(inv(h), vs(start[i], start[i + 1])) for i, h in enumerate((S, num(2), S))
    ] + [v]
    B = [
        add(inner(d, vs(w, d)), scale(num(q), t))
        for d, w, q in zip(d0, start, data["second_heights_linear"])
    ]
    G = original
    eta = mul(a0, sub(scale(add(I, rho), 1 + delta * t), num(1 + alpha * t)))
    rows = {}
    for kind, (pos, grad, val) in enumerate([(Z, shape, A), (Y, Q, B)]):
        for i, (z, g, v) in enumerate(zip(pos, grad, val)):
            c = sub(inner(g, z), v)
            rows[kind, "c", i] = c
            rows[kind, "v", i] = v
            for j, u in enumerate(pos):
                if i != j:
                    rows[kind, "own", i, j] = sub(add(c, val[j]), inner(g, u))
                rows[kind, "+", i, j] = sub(mul(eta, val[j]), inner(g, shift(u, 11)))
                rows[kind, "-", i, j] = neg(inner(g, shift(u, -11)))
    return G, rows


def audit(data):
    cap = F(data["parameter_cap"])
    d = 5
    nodes = [F(i, d) for i in range(d + 1)]
    evals = [evaluate(data, cap * x) for x in nodes]
    pd(evals[0][0])
    pd(evals[-1][0])
    # Invert the Bernstein point-evaluation matrix by rational Gauss-Jordan.
    A = [
        [comb(d, j) * x**j * (1 - x) ** (d - j) for j in range(d + 1)]
        + [F(i == j) for j in range(d + 1)]
        for i, x in enumerate(nodes)
    ]
    for i in range(d + 1):
        pivot = next(j for j in range(i, d + 1) if A[j][i])
        A[i], A[pivot] = A[pivot], A[i]
        A[i] = [x / A[i][i] for x in A[i]]
        for j in range(d + 1):
            if j != i:
                c = A[j][i]
                A[j] = [x - c * y for x, y in zip(A[j], A[i])]
    strict = zero = 0
    for key in evals[0][1]:
        y = [q[1][key] for q in evals]
        bb = []
        for row in A:
            q = O
            for coeff, v in zip(row[d + 1 :], y):
                q = add(q, scale(v, coeff))
            bb.append(sign(q))
        if all(x == 0 for x in bb):
            ok(key[1] in ("+", "-"), "unexpected zero margin")
            zero += 1
        else:
            ok(min(bb) >= 0 and bb[-1] > 0, f"failed Bernstein test {key}")
            strict += 1
    return strict, zero


if __name__ == "__main__":
    data = json.loads(
        (Path(__file__).resolve().parent / "certificates/universal.json").read_text()
    )
    print("Independent degree-five Bernstein audit:", audit(data))
