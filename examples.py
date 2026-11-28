"""Small-parameter finite instances obtained by exact groupwise Bernoulli bounds."""

from arithmetic import K, ONE, RHO, require
from family import build


def check(family, data):
    alpha = K.read(family["alpha"])
    delta = K.read(family["delta"])
    t = K.read(data["active_parameter"])
    cap = K.read(family["parameter_cap"])
    c = K.read(data["gain_coefficient"])
    require(
        t.sign() > 0
        and (cap - t).sign() >= 0
        and c.sign() > 0
        and (delta - (alpha - delta) / RHO - c).sign() >= 0,
        "lower bridge gain",
    )
    length = data["group_size"]
    m = data["doublings"]
    require(
        type(length) is int
        and type(m) is int
        and length > 0
        and m >= 0
        and (length * c * t - 1).sign() >= 0,
        "Bernoulli block length",
    )
    B = build(family)[-1][1][2][-1].at(t)
    groups = ((1 << m) - 1) // length
    lower = (K(2) ** groups) / (RHO**m)
    ratio = 4 * RHO ** (m + 2) * lower**2 * B
    require(
        (ratio - K.read(data["ratio_floor"])).sign() > 0
        and K.read(data["ratio_floor"]).sign() > 0,
        "explicit ratio floor",
    )
    # Coefficients in (||p_i||^2, <p_i,p_j>, ||p_j||^2) of the support increment divided by tau.
    require(data["support_increment_twice"] == [1, -2, 1], "first-row transformation")
    for C in map(K.read, data["products"]):
        require(
            (C - t).sign() >= 0 and (2 * RHO - 3 - C).sign() > 0, "declared smoothness"
        )
        offset = ONE / t - ONE / C
        require(
            offset.sign() >= 0 and offset + ONE / C == ONE / t, "unchanged first shadow"
        )
    return 2 ** (m + 2), groups, ratio
