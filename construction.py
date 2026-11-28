"""Construct an explicit period and a sufficient horizon for any rational product."""

import argparse
import json
from fractions import Fraction
from pathlib import Path

from arithmetic import K, ONE, RHO, require
from family import build, check


def bounds(family, product):
    product = Fraction(product)
    cap = Fraction(family["parameter_cap"])
    require(product > 0, "the proximal product must be positive")
    active = min(product, cap)
    t = K.read(active)
    alpha, delta = (K.read(family[key]) for key in ("alpha", "delta"))
    require(
        (delta - (alpha - delta) / RHO - K.read("1/1000")).sign() > 0,
        "Bernoulli gain coefficient",
    )
    _, inner, _, _, tables = build(family)
    lower_cost = None
    norm_cap = 1
    for first, (points, slopes, values) in zip((True, False), tables, strict=True):
        factor = t if first else ONE
        for z, p, value in zip(points, slopes, values, strict=True):
            height = factor * value.at(t)
            cost = factor * inner(p, z).at(t) - height
            for margin in (height, cost):
                require(margin.sign() > 0, "nonpositive support at the origin")
                if lower_cost is None or (margin - lower_cost).sign() < 0:
                    lower_cost = margin
            for square in (inner(z, z).at(t), factor**2 * inner(p, p).at(t)):
                require(square.sign() >= 0, "negative squared norm")
                norm_cap = max(norm_cap, square.floor_scaled(1) + 1)
    # norm_cap dominates every product of a slope norm and a point norm.
    threshold = (K(norm_cap) / lower_cost).floor_scaled(1) + 2
    required_bits = (threshold - 1).bit_length()
    group = -(-1000 * active.denominator // active.numerator)
    require((group * t - 1000).sign() >= 0, "Bernoulli group too short")
    k = 2
    while (1 << k) // group < 2 * (k + 1) + required_bits:
        k += 1
    period = (1 << k) + 1
    end_height = tables[1][2][-1].at(t)
    height_bits = max(0, (ONE / end_height).floor_scaled(1).bit_length())
    require((end_height * (1 << height_bits) - ONE).sign() >= 0, "terminal value")
    m = 0
    while ((1 << m) - 1) // group < 2 * m + height_bits + 1:
        m += 1
    return {
        "product": str(product),
        "active_parameter": str(active),
        "group_size": group,
        "cross_threshold": threshold,
        "period": period,
        "dimension": 11 * period,
        "all_dyadic_from": 1 << (m + 2),
    }


def audit(family, data):
    for example in data:
        require(
            bounds(family, example["product"]) == example, "explicit period or horizon"
        )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "product", help="positive rational gamma L, for example 1/100000000"
    )
    options = parser.parse_args()
    family_file = Path(__file__).resolve().parent / "certificates" / "universal.json"
    family = json.loads(family_file.read_text())
    check(family)
    print(json.dumps(bounds(family, options.product), indent=2))
