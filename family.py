"""Verify the parametric local block over a punctured interval in exact arithmetic."""

from itertools import combinations_with_replacement
from arithmetic import K, Poly, ZERO, RHO, ROOT, T, positive_definite, require

PAIRS = list(combinations_with_replacement(range(11), 2))


# Spatial vectors are sparse vectors over the polynomial ring.
def vec(i, c=1):
    return {i: Poly(c)} if c else {}


def add(v, w):
    s = dict(v)
    for i, c in w.items():
        s[i] = s.get(i, Poly()) + c
    return {i: c for i, c in s.items() if c}


def scale(c, v):
    return {i: Poly(c) * a for i, a in v.items() if c and a}


def times(c, v):
    return tuple(scale(c, z) for z in v)


def minus(v, w):
    return tuple(add(z, scale(-1, u)) for z, u in zip(v, w, strict=True))


def build(data):
    alpha, delta = map(K.read, (data["alpha"], data["delta"]))
    eps = K.read(data["endpoint_coefficient"])
    g0, g1 = [[K.read(v) for v in data[name]] for name in ("gram_base", "gram_linear")]
    require(len(g0) == len(g1) == len(PAIRS), "wrong Gram size")
    G = [[None] * 11 for _ in range(11)]
    for (i, j), a, b in zip(PAIRS, g0, g1):
        G[i][j] = G[j][i] = Poly([a, b])
    require(G[0][0] == Poly(1), "unit initial radius")

    def local(v, w):
        return sum(
            (a * b * G[i][j] for i, a in v.items() for j, b in w.items()), Poly()
        )

    def ip(v, w):
        return sum((local(a, b) for a, b in zip(v, w, strict=True)), Poly())

    a0 = RHO**-2
    Wbase = [(vec(0), {}), (vec(1), vec(2)), (vec(3), vec(4)), ({}, vec(0, -a0))]
    w = [*Wbase[:3], times(1 + alpha * T, Wbase[3])]
    d = [
        times(1 / h, minus(w[i], w[i + 1])) for i, h in enumerate((ROOT, K(2), ROOT))
    ] + [times(1 + delta * T, Wbase[3])]
    # The true first slope is t times the vector P below.
    p = [
        (vec(5), vec(6)),
        (vec(7), vec(8)),
        (vec(9), vec(10)),
        times(eps * T, Wbase[3]),
    ]
    q = [minus(di, times(T, pi)) for di, pi in zip(d, p)]
    y = [minus(minus(u, times(T, pi)), di) for u, pi, di in zip(w, p, d)]
    z = [minus(u, times(1 + T, pi)) for u, pi in zip(w, p)]
    A = [Poly(K.read(v)) for v in data["first_heights_scaled"]] + [
        eps * T * a0 * a0 * K.read("1/2")
    ]
    require(len(A) == 4 and len(data["second_heights_linear"]) == 4, "height count")
    # Second base heights are diagonal inner products at t=0.
    B = [
        Poly([ip(v, u).at(ZERO), K.read(b)])
        for v, u, b in zip(q, y, data["second_heights_linear"], strict=True)
    ]
    eta = a0 * ((1 + delta * T) * (1 + RHO) - (1 + alpha * T))
    return G, ip, local, eta, [(z, p, A), (y, q, B)]


def margins(data):
    G, ip, local, eta, tables = build(data)
    for kind, (points, slopes, values) in zip(("f", "g"), tables):
        for i, (z, p, v) in enumerate(zip(points, slopes, values, strict=True)):
            c = ip(p, z) - v
            yield (kind, "value", i), v
            yield (kind, "cost", i), c
            for j, (u, h) in enumerate(zip(points, values, strict=True)):
                if i != j:
                    yield (kind, "within", i, j), c + h - ip(p, u)
                yield (kind, "forward", i, j), eta * h - local(p[1], u[0])
                yield (kind, "backward", i, j), -local(p[0], u[1])


def check(data):
    cap = K.read(data["parameter_cap"])
    alpha, delta = K.read(data["alpha"]), K.read(data["delta"])
    require(
        cap.sign() > 0
        and (alpha - delta).sign() > 0
        and (delta - (alpha - delta) / RHO).sign() > 0,
        "growth parameters",
    )
    G, _, _, eta, tables = build(data)
    for point in (ZERO, cap):
        positive_definite([[entry.at(point) for entry in row] for row in G])
    counts = [0, 0]
    degree = 0
    for key, h in margins(data):
        if not h:
            require(key[1] in ("forward", "backward"), f"unexpected equality {key}")
            counts[1] += 1
            continue
        d = next(i for i, z in enumerate(h) if z.sign())
        lower = h[d] + sum(
            (z * cap**j for j, z in enumerate(h[d + 1 :], 1) if z.sign() < 0), ZERO
        )
        require(lower.sign() > 0, f"polynomial lower bound {key}, order {d}, {lower}")
        degree = max(degree, len(h) - 1)
        counts[0] += 1
    return counts, degree
