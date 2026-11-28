"""Exact cyclic-site certificate. Only the three overlapping residue classes matter."""

from arithmetic import ONE, RHO, require
from finite import material, dot, verify_table


def threshold(table, sd):
    def cut(v, c):
        return {i % sd: x for i, x in v.items() if i // sd == c}

    def same(p, z):
        return dot(p, z)

    def ahead(p, z):
        return dot(cut(p, 1), cut(z, 0))

    def behind(p, z):
        return dot(cut(p, 0), cut(z, 1))

    def limits(fn, rev):
        large = []
        for i in table:
            for j in table:
                large += [fn(i.p, j.z) / j.v, rev(i.p, j.z) / i.c]
        return max(1, 1 + max(a.floor_scaled(1) for a in large))

    return [limits(same, same), limits(ahead, behind), limits(behind, ahead)]


def check(data):
    k, sd, a, b, L, W, X, Y, D, first, second = material(data)
    P = data["period"] if "period" in data else 2 ** data["period_level"]
    require(type(P) is int and P >= 3, "period must be at least three")

    def eta(j):
        return a * (b * (1 + RHO ** (k + j - 1)) - 1)

    require(eta(0).sign() > 0, "positive first bridge")
    tables = [first, second]
    lim = [1, 1, 1]

    def cut_dot(p, z, orientation):
        s = sd if orientation == 1 else -sd
        return dot({i - s: c for i, c in p.items() if 0 <= i - s < 2 * sd}, z)

    for table in tables:
        verify_table(table)
        require(
            all(r.c.sign() > 0 and r.v.sign() > 0 for r in table),
            "strict origin margins",
        )
        th = threshold(table, sd)
        lim = [max(x, y) for x, y in zip(lim, th)]

    def support(r, which):
        require(r.sign() > 0, "positive scale")
        if (r - lim[which]).sign() >= 0:
            return
        for table in tables:
            for s in table:
                for t in table:
                    xy = (
                        dot(s.p, t.z)
                        if which == 0
                        else cut_dot(s.p, t.z, 1 if which == 1 else -1)
                    )
                    yx = (
                        dot(s.p, t.z)
                        if which == 0
                        else cut_dot(s.p, t.z, -1 if which == 1 else 1)
                    )
                    require(
                        (s.c / r + r * t.v - xy).sign() >= 0
                        and (s.c * r + t.v / r - yx).sign() >= 0,
                        f"cyclic support class {which}",
                    )

    def nu(i):
        return (i & -i).bit_length() - 1

    # R_n is the minimum product for any window of n consecutive bridges.
    # Use an independent anchor length B0. It need not equal the spatial period.
    anchor = data.get("anchor_level", 7)
    B0 = 2**anchor
    low = [ONE]
    for i in range(1, B0 + 1):
        low.append(low[-1] * eta(nu(i)))
    S = low[-1]
    require((S - 1).sign() > 0, "anchor growth")
    minimum = ONE
    for v in low[:-1]:
        if (v - minimum).sign() < 0:
            minimum = v
    bound = minimum
    chunks = 0
    while (bound - max(lim)).sign() < 0:
        bound *= S
        chunks += 1
    last = max(2, chunks * B0)
    for i in range(len(low), last):
        low.append(low[-1] * eta(nu(i)))
    exp = last.bit_length()
    B = 2**exp
    e = [eta(j) for j in range(exp)]

    def windows(n):
        masks = set()
        for j in range(B):
            c = [(j + n) // (1 << h) - j // (1 << h) for h in range(exp + 1)]
            masks.add(tuple([c[h] - c[h + 1] for h in range(exp)] + [c[-1]]))
        return masks

    counts = 0
    for n in range(1, last):
        kind = {0: 0, 1: 1, P - 1: 2}.get(n % P)
        if kind is None or (low[n] - lim[kind]).sign() >= 0:
            continue
        for multiplicities in windows(n):
            base = ONE
            for z, p in zip(e, multiplicities[:-1]):
                base *= z**p
            if not multiplicities[-1]:
                support(base, kind)
                counts += 1
                continue
            require(multiplicities[-1] == 1, "window length")
            j = exp
            while (base * eta(j) - lim[kind]).sign() < 0:
                support(base * eta(j), kind)
                counts += 1
                j += 1
    # Quantitative crossing and persistence from the given seed level.
    j0 = data["first_certified_doublings"]
    u = ONE
    for j in range(j0):
        u = eta(j) * u * u
    value = second[-1].v
    require(
        (u - 1).sign() > 0
        and (eta(j0) - 1).sign() > 0
        and (4 * RHO ** (k + j0) * u * u * value - 1).sign() > 0,
        "first persistent crossing",
    )
    return sd * P, P, counts, lim, k + j0
