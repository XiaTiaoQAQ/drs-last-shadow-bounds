"""Exact lower-bound certificates with the specified smoothness in the active block."""

from arithmetic import K, RHO, require
from finite import material, dot, verify_table


def check(data):
    k, sd, a, b, L, w, x, y, d, A, B = material(data)
    J = data["tail_level"]
    m = data["doublings"]
    require(min(m, J) >= 0, "invalid doubling count")

    def eta(j):
        return a * (b * (1 + RHO ** (k + j - 1)) - 1)

    require(eta(0).sign() > 0, "bridge positivity")
    for tab in (A, B):
        verify_table(tab)
        for i in tab:
            require(i.v.sign() > 0 and i.c.sign() > 0, "strict origin support")
            for j in tab:
                fwd = dot(
                    {l - sd: z for l, z in i.p.items() if l >= sd},
                    {l: z for l, z in j.z.items() if l < sd},
                )
                back = dot(
                    {l: z for l, z in i.p.items() if l < sd},
                    {l - sd: z for l, z in j.z.items() if l >= sd},
                )
                for h in range(J):
                    r = eta(h)
                    require(
                        (i.c / r + r * j.v - fwd).sign() >= 0
                        and (i.c * r + j.v / r - back).sign() >= 0,
                        "adjacent support",
                    )
                require(
                    (eta(J) * j.v - fwd).sign() >= 0
                    and (eta(J) * i.c - back).sign() >= 0,
                    "uniform tail support",
                )
    # Outward dyadic bounds avoid algebraic integers with O(2**m) bits.
    scale = 1 << 160
    u = scale
    for j in range(m):
        u = (eta(j).floor_scaled(scale) * u * u) // scale**2
    low = K(u, 0, scale)
    ratio = 4 * RHO ** (m + k) * low**2 * B[-1].v
    require(
        (low - 1).sign() > 0 and (eta(m) - 1).sign() > 0 and (ratio - 1).sign() > 0,
        "persistent violation",
    )
    return 2 ** (m + k), ratio
