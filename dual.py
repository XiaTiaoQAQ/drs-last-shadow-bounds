"""Exact unrestricted-function upper certificates for selected Algorithm 2/3 parameters."""

from fractions import Fraction as Q
from arithmetic import require


def plus(x, y, k=1):
    s = x.copy()
    for j, t in y.items():
        s[j] = s.get(j, 0) + k * t
        if not s[j]:
            del s[j]
    return s


def setup(data):
    alg = data["algorithm"]
    n = data["N"]
    L = Q(data["L"])
    lam = Q(data["lambda"])
    require(
        n >= 1 and 0 < lam and L > 0 and alg in ("constant", "momentum"),
        "invalid dual parameters",
    )
    if alg == "momentum":
        require(lam <= 1 and L <= 1, "momentum domain")
    else:
        require(lam**2 - lam - 1 < 0, "constant relaxation domain")
    m = 2 * n + 2
    s = 1 + (Q(n * n + 7 * n - 8, 8) if alg == "momentum" else n - 1) * lam
    witness = [2 * s] + [v for _ in range(n) for v in (Q(0), Q(1))] + [Q(0)]
    fs = [({}, -1, -1)]
    gs = fs[:]
    w = {0: Q(1)}
    u = w
    for k in range(1, n + 1):
        i = 2 * k - 1
        j = i + 1
        p = {i: Q(1)}
        q = {j: Q(1)}
        x = plus(w, p, -1)
        y = plus(plus(x, p, -1), q, -1)
        offset = Q(k * k + 7 * k - 8, 8) if alg == "momentum" else k - 1
        actual = sum(witness[j] * t for j, t in x.items())
        require(
            actual == 2 * s - offset * lam and actual > 1,
            "equality trajectory in positive branch",
        )
        fs.append((x, i, k - 1))
        gs.append((y, j, n + k))
        v = plus(w, plus(p, q), -lam)
        w = plus(v, plus(v, u, -1), Q(k, k + 3) if alg == "momentum" else Q(0))
        u = v
    fs.append((y, m - 1, n))
    require(sum(witness[j] * t for j, t in y.items()) == s, "last iterate timing")

    def edges():
        for smooth, rows in ((True, fs), (False, gs)):
            for a, (xi, p, i) in enumerate(rows):
                for b, (xj, q, j) in enumerate(rows):
                    if a == b or (not smooth and b == 0):
                        continue
                    entries = []
                    if q >= 0:
                        for l, t in plus(xi, xj, -1).items():
                            entries.extend([(l, q, t / 2), (q, l, t / 2)])
                    if smooth:
                        dif = [(l, t) for l, t in ((p, 1), (q, -1)) if l >= 0]
                        entries.extend(
                            (l, h, Q(t * v) / (2 * L)) for l, t in dif for h, v in dif
                        )
                    yield i, j, entries

    return m, s, witness, edges


def verify(data):
    m, s, v, edges = setup(data)
    n = data["N"]
    S = [[Q(0) for _ in range(m)] for _ in range(m)]
    bal = [Q(0)] * (2 * n + 1)
    S[0][0] = 1 / (4 * s)
    for weight, (i, j, terms) in zip(map(Q, data["weights"]), edges(), strict=True):
        require(weight >= 0, "negative dual multiplier")
        if i >= 0:
            bal[i] += weight
        if j >= 0:
            bal[j] -= weight
        for row, col, t in terms:
            S[row][col] += weight * t
    bal[n] += 1
    bal[-1] += 1
    require(not any(bal), "failed flow equation")
    require(all(sum(x * y for x, y in zip(row, v)) == 0 for row in S), "null direction")
    # Congruence using exact rational LDL pivots; first coordinate of v is nonzero.
    for k in range(1, m):
        pivot = S[k][k]
        require(pivot > 0, f"restricted dual pivot {k}")
        for i in range(k + 1, m):
            a = S[i][k] / pivot
            for j in range(i, m):
                S[i][j] -= a * S[k][j]
                S[j][i] = S[i][j]
    return m - 1, len(data["weights"])
