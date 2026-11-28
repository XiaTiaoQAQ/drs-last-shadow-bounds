"""Exact replay of a dense, low-dimensional first-half interpolation table."""
import json
from pathlib import Path
from arithmetic import K, ONE, ZERO, RHO, require, enclosure
from finite import Row, dot, sub, scaled, steps, verify_table


def check(data):
    n = data["prefix_queries"]
    level = n.bit_length()
    require(n >= 2 and n == 2**(level - 1), "dyadic prefix")
    dim = data["dimension"]
    unit, end = {0: ONE}, {1: ONE}
    L, a, b = [K.read(data[k]) for k in ("L", "a", "b")]
    require(data["gamma"] == "1" and L.sign() > 0 and (2 * RHO - 3 - L).sign() > 0, "parameters")
    require(a.sign() > 0 and b.sign() > 0 and (ONE - b).sign() >= 0, "return coefficients")
    den = data["coordinate_denominator"]
    hd = data["height_denominator"]
    require(type(den) is int and type(hd) is int and min(den, hd) > 0, "denominators")

    def vector(row):
        require(len(row) == dim and all(type(v) is int for v in row), "coordinate row")
        return {i: K(v, 0, den) for i, v in enumerate(row) if v}

    w = [unit, *map(vector, data["W"]), scaled(-a, end)]
    p = list(map(vector, data["P"]))
    require(len(w) == len(p) == len(data["A"]) == len(data["B"]) == n, "row count")
    hs = steps(level)
    ds = [scaled(ONE / hs[i], sub(w[i], w[i+1])) for i in range(n-1)] + [scaled(b, w[-1])]
    tables = [[], []]
    state = unit
    for i, (wi, pi, di) in enumerate(zip(w, p, ds, strict=True)):
        require(state == wi, "prefix update")
        x = sub(wi, pi)
        y = sub(x, di)
        qi = sub(sub(scaled(2, x), wi), y)
        require(qi == sub(di, pi), "second proximal inclusion")
        tables[0].append(Row(sub(x, scaled(ONE / L, pi)), pi, K(data["A"][i], 0, hd)))
        tables[1].append(Row(y, qi, K(data["B"][i], 0, hd)))
        state = sub(state, scaled(hs[i], di))
    R = a * (b * hs[n-1] - ONE)
    require(state == scaled(R, end) and R.sign() > 0, "middle state")
    slope = scaled(R / (2 * RHO**(level-1)), end)
    for i in range(n, 2*n):
        y = sub(state, slope)
        tables[0].append(Row(state, {}, ZERO))
        tables[1].append(Row(y, slope, dot(slope, y)))
        if i < 2*n-1:
            state = sub(state, scaled(hs[i], slope))
    tables[0].append(Row(y, {}, ZERO))
    for table in tables:
        verify_table(table)
    value = dot(slope, y)
    ratio = 4 * RHO**level * value
    require(y == scaled(R/2, end) and ratio == RHO*R*R and (ratio-1).sign() > 0, "terminal objective")
    return dim, value, ratio


if __name__ == "__main__":
    path = Path(__file__).resolve().parent / "certificates/compact-128.json"
    d, value, ratio = check(json.loads(path.read_text()))
    print(f"N=128, d={d}, gap {enclosure(value,12)}, ratio {enclosure(ratio,9)}")
