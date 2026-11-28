"""Independent full-trajectory replay for the sharp horizon and example blocks."""

from dataclasses import dataclass
from arithmetic import K, ONE, ZERO, RHO, require


def steps(k):
    p = []
    for j in range(k):
        p = p + [ONE + RHO ** (j - 1)] + p
    return p


def dot(x, y):
    if len(x) > len(y):
        x, y = y, x
    return sum((v * y[i] for i, v in x.items() if i in y), ZERO)


def scaled(k, x):
    return {i: k * v for i, v in x.items() if k != ZERO and v != ZERO}


def sub(x, y):
    z = x.copy()
    for i, v in y.items():
        z[i] = z.get(i, ZERO) - v
        if z[i] == ZERO:
            del z[i]
    return z


@dataclass
class Row:
    z: dict
    p: dict
    v: K

    def __post_init__(self):
        self.c = dot(self.z, self.p) - self.v


def verify_table(table):
    for i, row in enumerate(table):
        require(row.v.sign() >= 0 and row.c.sign() >= 0, f"origin {i}")
        for j, b in enumerate(table):
            require(
                (row.c + b.v - dot(row.p, b.z)).sign() >= 0, f"global support {i},{j}"
            )


def material(data):
    k, sd, den, hd = (
        data[s]
        for s in (
            "block_level",
            "site_dimension",
            "coordinate_denominator",
            "height_denominator",
        )
    )
    require(min(k, sd, den, hd) > 0, "invalid scales")
    n = 2**k
    a, b, L = map(K.read, [data[s] for s in ("a", "b", "L")])
    require(
        a.sign() > 0
        and b.sign() > 0
        and (ONE - b).sign() >= 0
        and L.sign() > 0
        and (2 * RHO - 3 - L).sign() > 0,
        "parameters",
    )
    unit = {0: ONE}

    def vec(x):
        require(len(x) == 2 * sd, "wrong vector length")
        return {i: K(v, 0, den) for i, v in enumerate(x) if v}

    w = [unit, *map(vec, data["W"]), {sd: -a}]
    p = list(map(vec, data["P"]))
    require(
        len(w) == len(p) == len(data["A"]) == len(data["B"]) == n, "wrong block length"
    )
    d = [
        scaled(ONE / h, sub(u, v))
        for u, v, h in zip(w[:-1], w[1:], steps(k), strict=True)
    ] + [scaled(b, w[-1])]
    x = [sub(u, v) for u, v in zip(w, p)]
    y = [sub(u, v) for u, v in zip(x, d)]
    q = [sub(u, v) for u, v in zip(d, p)]
    first = [
        Row(sub(u, scaled(ONE / L, v)), v, K(h, 0, hd))
        for u, v, h in zip(x, p, data["A"])
    ]
    second = [Row(u, v, K(h, 0, hd)) for u, v, h in zip(y, q, data["B"])]
    return k, sd, a, b, L, w, x, y, d, first, second


def verify(data, level, full=True):
    k, sd, a, b, L, W, X, Y, D, first, second = material(data)
    n = 2**k
    N = 2**level
    half = N // 2
    blocks = half // n
    require(half == blocks * n and blocks > 0, "invalid prefix")
    h = steps(level)
    state = {0: ONE}
    R = ONE
    tables = [[], []]
    for block in range(blocks):

        def place(v):
            return {i + sd * block: c * R for i, c in v.items()}

        for j in range(n):
            i = block * n + j
            require(state == place(W[j]), f"source state {i}")
            x, y = place(X[j]), place(Y[j])
            p, q = place(first[j].p), place(second[j].p)
            require(
                p == sub(state, x) and q == sub(sub(scaled(K(2), x), state), y),
                f"prox inclusions {i}",
            )
            for table, local in zip(tables, (first[j], second[j])):
                table.append(Row(place(local.z), place(local.p), R * R * local.v))
            state = sub(state, scaled(h[i], sub(x, y)))
        R *= a * (b * h[block * n + n - 1] - ONE)
        require(R.sign() > 0, "bridge sign")
    u = {sd * blocks: ONE}
    require(state == scaled(R, u), "suffix initial state")
    s = RHO ** (level - 1)
    rate = R / (2 * s)
    slope = scaled(rate, u)
    for i in range(half, N):
        x = state
        y = sub(x, slope)
        require(dot(u, y).sign() > 0, "tail sign")
        tables[0].append(Row(x, {}, ZERO))
        tables[1].append(Row(y, slope, dot(slope, y)))
        if i < N - 1:
            state = sub(state, scaled(h[i], sub(x, y)))
    tables[0].append(Row(y, {}, ZERO))
    require(y == scaled(R / 2, u), "last shadow")
    if full:
        for table in tables:
            verify_table(table)
    observed = dot(slope, y)
    ratio = 4 * RHO**level * observed
    require((ratio - ONE).sign() > 0, "failed conjecture crossing")
    return sd * (blocks + 1), observed, ratio
