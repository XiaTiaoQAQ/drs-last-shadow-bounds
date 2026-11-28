"""Reproduce the extension results, including the published lower side. Python 3.10+."""

from pathlib import Path
import hashlib
import json
import subprocess
import sys
from arithmetic import K, RHO, require, enclosure
from family import check as parametric
from independent_family import audit as bernstein
from examples import check as small_products
from construction import audit as period_bounds
from finite import verify as horizon
from direct import check as direct_check
from folding import check as fixed
from scalar import check as scalar
from dual import verify as upper
from momentum_witness import check as momentum_integer
from momentum_intervals import verify as momentum_dyadic
from constant_uniform import verify as uniform_constant
from compact_horizon import check as compact
from constant_adjacent import verify as adjacent_constant
from constant_prefix import verify as constant_prefix
from constant_transfer import verify as constant_transfer
from constant_complete import verify as constant_complete
from dense_ring import check as dense_ring
from bounded_orbit import verify as bounded_orbit
from colored_ring import audit as colored_ring
from truncated_word import audit as block_word
from fixed_twelve import audit as fixed_twelve
from independent_twelve import audit as integer_twelve

HERE = Path(__file__).resolve().parent
CERT = HERE / "certificates"


def read(name):
    return json.loads((CERT / name).read_text())


def main():
    print("Silver DRS extensions | exact reproducibility record", flush=True)
    print(
        "C = gamma L. Radius one. Every ratio uses the objective at the final second shadow.",
        flush=True,
    )
    family = read("universal.json")
    a, m = parametric(family)
    b = bernstein(family)
    require(tuple(a) == b == (96, 8), "independent check disagreement")
    print(
        f"Four-query family 0 < t <= {family['parameter_cap']}: {a[0]} strictly positive polynomials, {a[1]} zero cross terms, two positive definite endpoint Grams. Maximum actual degree {m}.",
        flush=True,
    )
    print(
        "Independent rational Bernstein interpolation on six exact nodes: PASS.",
        flush=True,
    )
    periods = read("period-bounds.json")
    period_bounds(family, periods)
    for row in periods:
        print(
            f"Constructive bound C={row['product']}: fixed d={row['dimension']}, every dyadic N >= {row['all_dyadic_from']} violates.",
            flush=True,
        )
    data = read("small-products.json")
    n, groups, lo = small_products(family, data)
    print(
        f"Exact products {', '.join(data['products'])}: N={n}, {groups} Bernoulli groups, ratio > {data['ratio_floor']}.",
        flush=True,
    )
    for den in (2, 4, 10, 100):
        data = read(f"direct-{den}.json")
        require(K.read(data["L"]) == K(1, 0, den), "direct smoothness")
        n, ratio = direct_check(data)
        require((ratio - K(ratio.floor_scaled(1))).sign() > 0, "strict printed ratio")
        print(
            f"Active four-query block L=1/{den}: N={n}, ratio > {ratio.floor_scaled(1)} (160-bit dyadic lower recurrence).",
            flush=True,
        )
    print("Prior upper bounds, archived checker:", flush=True)
    subprocess.run(
        [
            sys.executable,
            "-B",
            "-S",
            str(HERE / "prior" / "verify.py"),
            "--psd",
            "interval",
            "1",
            "2",
            "3",
            "4",
            "5",
            "6",
        ],
        check=True,
    )
    for n in (128, 256, 512):
        data = read(f"horizon-{n}.json")
        require(K.read(data["L"]) == K(9, 0, 5), "wrong horizon smoothness")
        d, g, r = horizon(data, n.bit_length() - 1)
        print(
            f"N={n}: d={d}, {n - 1} updates, {n * n + (n + 1) ** 2} ordered row pairs plus origin. Gap {enclosure(g, 12)}, ratio {enclosure(r, 9)}.",
            flush=True,
        )
    for n in (128, 256, 512):
        witness = read(f"compact-{n}.json")
        require(2*witness["prefix_queries"]==n, "dense horizon")
        dim, value, ratio = compact(witness)
        print(f"Compact N={n}: d={dim}, all {n*n+(n+1)**2} ordered support pairs plus origin. "
              f"Gap {enclosure(value,12)}, ratio {enclosure(ratio,9)}.", flush=True)
    d, n0, ct = dense_ring(read("fixed-anchor.json"))
    print(f"Fixed anchor ring: d={d}, C=457/250, all dyadic N >= {n0} violate and gaps diverge; "
          f"{ct} adjacent seam depths checked directly.", flush=True)
    dims, horizon0, pairs, discrete = colored_ring(CERT)
    print(f"Signed private periods: fixed d={dims}, every dyadic N >= {horizon0} violates, objective gaps diverge. {pairs} overlapping comparisons and {discrete} exceptional discretizations.", flush=True)
    n, d, _, sq, _, pairs = block_word(read("expanded-bridge.json"), closed=False)
    require(n == 256 and d == 12 and (sq-K.read("1.0939495654")).sign()>0
            and (K.read("1.0939495655")-sq).sign()>0, "expanded bridge bounds")
    print(f"Canonical bridge {n}, d={d}: squared post-update radius {enclosure(sq,10)}. "
          f"Open set of starts, {pairs} strict exposed-face comparisons.", flush=True)
    cycle = read("fixed-twelve.json")
    local, rays, minima, level, value, growth = fixed_twelve(cycle)
    _, pairs, projections, threshold, gap = integer_twelve(cycle)
    require((local, rays, minima, level) == (pairs, projections, 0, threshold)
            and value == K.read(gap) and growth == K(-11,8,32), "twelve-dimensional replays")
    first_ratio = 4*RHO**level*value
    require((first_ratio-K.read("1.472646427")).sign() > 0
            and (K.read("1.472646428")-first_ratio).sign() > 0, "first fixed-pair violation")
    print(f"Fixed d=12, C=457/250: {local} strict supports, {rays} axial comparisons, "
          f"128 terminal zero-plane tests. All positive multiples of 128 have exact F={gap}. "
          f"First violating dyadic on this pair N={2**level}, ratio {enclosure(first_ratio,9)}. Every later dyadic violates. "
          f"Post-dyadic objectives diverge, quadratic coefficient {enclosure(growth,11)}. "
          "Independent integer replay agrees.", flush=True)
    bounded_orbit(read("bounded-orbit.json"))
    print("Finite-dimensional bounded pre- and post-seam subsequences: exact shadow square and silver seam identities PASS.", flush=True)
    ring = read("fixed-ring.json")
    dimension, period, checks, limits, level = fixed(ring)
    print(
        f"Fixed ring: d={dimension}, {period} sites, L={ring['L']}, all dyadic N >= {2**level} strictly violate; dyadic objective gaps tend to infinity.",
        flush=True,
    )
    print(
        f"All-lag audit: {checks} directly checked window scales, sufficient scale-ratio thresholds {limits}.",
        flush=True,
    )
    print(
        f"Scalar constant-relaxation crossing proof: {scalar(read('scalar-constant.json'))} positive monomials and both endpoint identities.",
        flush=True,
    )
    for n in (8, 16, 32):
        for alg, lam, L in [("constant", "8/5", "183/100"), ("momentum", "1", "1")]:
            name = f"{alg}-{n}.json"
            data = read(name)
            require(
                (data["algorithm"], data["N"], data["lambda"], data["L"])
                == (alg, n, lam, L),
                "wrong dual statement",
            )
            rank, weights = upper(data)
            print(
                f"{alg} N={n}, lambda={lam}, smoothness cap={L}: {weights} nonnegative rational multipliers, exact flows, PSD rank {rank}.",
                flush=True,
            )
    uniform_constant(read("constant-underrelaxed.json"))
    print("Algorithm 2 all N, arbitrary d, 0 < lambda <= 1, C <= lambda^10/10^7: "
          "symbolic graph identities, coefficient signs, uniform estimates and "
          "three independent rational Gram reconstructions PASS.", flush=True)
    adjacent_constant(read("constant-adjacent.json"))
    print("Algorithm 2 all N and d: 2C <= lambda, C+lambda <= 2, lambda*(C+lambda) <= 2. Exact polynomial completion and four independent polarized full-Gram reconstructions PASS.",flush=True)
    for n in (2, 3, 4):
        case=read(f"constant-{n}.json")
        require((case["algorithm"],case["N"],case["lambda"],case["L"])==("constant",n,"1","183/100"),"unit relaxation short case")
        upper(case)
    print(f"Algorithm 2 all N and d, lambda=1, C<=1: {constant_prefix(read('constant-prefix.json'))} positive exact prefix pivots, short cases 2, 3, 4 replayed.",flush=True)
    for n in range(5,12):
        case=read(f"unit-{n}.json")
        require((case["algorithm"],case["N"],case["lambda"],case["L"])==("constant",n,"1","183/100"),"unit full-cap short case")
        upper(case)
    _, pivots=constant_transfer(read("constant-unit-full.json"))
    print(f"Algorithm 2, lambda=1, all d, all N, entire original C interval: {pivots} positive prefix pivots, two length-two interpolation transfers, six positive Bernstein matrices, N=2..11 independently replayed. For N>=2 C<=183/100.",flush=True)
    boxes,transitions,finite_cells,golden_cells=constant_complete(CERT)
    print(f"Algorithm 2, Conjecture 5.1, all N and all d, 0 < C <= 2sqrt(2)-1, 0 < lambda <= golden ratio. Short-time analytic budget, {len(boxes)} physical-time slices, Bernstein leaf counts {[(v[0][1],v[1][1]) for v in boxes]}, exact initial and terminal balances. N=3..22: {finite_cells} short intervals. N=2: {golden_cells} intervals and extra golden-ratio null direction. N>=23: prefix/transition/half-line counts {transitions}. Sharpness attained.",flush=True)
    for name in ("momentum-counterexample.json", "momentum-finite.json"):
        data = read(name)
        momentum_integer(data)
        count = momentum_dyadic(data)
        print(f"Algorithm 3 {name}, N={data['queries']}, lambda={data['lambda']}, "
              f"ratio in {tuple(data['ratio_interval'])}, {count} nonnegative branches. "
              "Integer and independent dyadic replays agree.", flush=True)
    subprocess.run(
        [sys.executable, "-B", "-S", str(HERE / "lean" / "audit.py"), "--recorded"],
        check=True,
    )
    print("SHA-256 of exact certificate JSON files")
    for p in sorted(
        [*CERT.glob("*.json"), *(HERE / "prior/certificates").glob("*.json")]
    ):
        print(hashlib.sha256(p.read_bytes()).hexdigest(), p.relative_to(HERE))
    print("PASS")


if __name__ == "__main__":
    main()
