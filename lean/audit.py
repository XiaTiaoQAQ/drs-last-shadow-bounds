"""Match Lean literals to the JSON certificates and optionally repeat the kernel audit."""

import argparse
import ast
import hashlib
import json
from pathlib import Path
from fractions import Fraction
import re
import subprocess


HERE = Path(__file__).resolve().parent
CERT = HERE.parent / "certificates"
THEOREMS = {
    "Universal.lean": (
        "SilverExtension",
        (
            "exact_scaling",
            "seam_margin",
            "bernstein_inverse",
            "first_supports",
            "second_supports",
            "gram_left",
            "gram_right",
        ),
    ),
    "FixedTwelve.lean": (
        "FixedTwelve",
        ("exact_word", "first_axial_exposure", "second_axial_exposure", "ray_and_gap"),
    ),
    "Momentum.lean": ("MomentumWitness", ("indicator_bound", "finite_bound")),
    "Horizon128.lean": (
        "Silver128",
        (
            "exact_geometry",
            "first_supports",
            "second_supports",
            "affine_suffix",
            "ratio_interval",
        ),
    ),
    "TwelveSupports.lean": (
        "TwelveSupports",
        ("exact_geometry", "terminal_zero", "reconstructed_tables", "first_supports", "second_supports"),
    ),
}


def check(condition, message):
    if not condition:
        raise ValueError(message)


def literal(source, name):
    match = re.search(r"^def " + name + r" : [^\n]*? := (.+)$", source, re.MULTILINE)
    check(match is not None, "missing Lean constant " + name)
    return ast.literal_eval(match.group(1).replace("⟨", "(").replace("⟩", ")"))


def bindings():
    family = json.loads((CERT / "universal.json").read_text())
    source = (HERE / "Universal.lean").read_text()
    den = literal(source, "denG")
    for var, key in (
        ("gBase", "gram_base"),
        ("gLin", "gram_linear"),
        ("aBase", "first_heights_scaled"),
        ("bLin", "second_heights_linear"),
    ):
        table = literal(source, var)
        for (x, y), (a, b, q) in zip(table, family[key], strict=True):
            check(
                (x * q, y * q) == (den * a, den * b),
                "universal cross-format input " + var,
            )
    check(
        (
            family["alpha"],
            family["delta"],
            family["endpoint_coefficient"],
            family["parameter_cap"],
            literal(source, "dt"),
        )
        == ("1/500", "3/2000", "1/100000000", "1/5000", 25000),
        "parameter mismatch",
    )
    data = json.loads((CERT / "horizon-128.json").read_text())
    source = (HERE / "Horizon128.lean").read_text()
    for key in ("W", "P", "A", "B"):
        check(
            literal(source, "raw" + key) == data[key],
            "horizon cross-format input " + key,
        )
    for var, key in (
        ("coordinateDen", "coordinate_denominator"),
        ("heightDen", "height_denominator"),
    ):
        check(literal(source, var) == data[key], "horizon denominator " + var)
    check(
        (data["block_level"], data["site_dimension"], data["a"], data["b"], data["L"])
        == (3, 4, "17/200", "9/10", "9/5"),
        "horizon constants",
    )
    data = json.loads((CERT / "fixed-twelve.json").read_text())
    source = (HERE / "FixedTwelve.lean").read_text()
    for name in ("W", "P"):
        check(literal(source, "raw"+name) == [row[0] for row in data[name]], "twelve-dimensional axial "+name)
    check((literal(source, "coordinateDen"), literal(source, "heightDen"), literal(source, "terminalB")) ==
          (data["coordinate_denominator"], data["height_denominator"], data["B"][-1]), "twelve-dimensional scales")
    check((data["level"], data["dimension"], data["gamma"], data["L"], data["terminal_fraction"],
           data["incoming_first_slope"], data["all_dyadic_level"]) ==
          (7,12,"1","457/250","9/10","1/4",25), "twelve-dimensional parameters")
    source = (HERE / "TwelveSupports.lean").read_text()
    for key in ("W", "P", "A", "B"):
        check(literal(source, "raw"+key) == data[key], "complete twelve-dimensional input "+key)
    check((literal(source,"coordinateDen"),literal(source,"heightDen")) ==
          (data["coordinate_denominator"],data["height_denominator"]), "complete support scales")
    source = (HERE / "Momentum.lean").read_text()
    for name, finite, decl in [("momentum-counterexample", False, "indicator_bound"), ("momentum-finite", True, "finite_bound")]:
        m = json.loads((CERT / (name+".json")).read_text())
        check((m["axis"],m["start"],m["lambda"],m["envelope_curvatures"],m.get("vertical_quadratic")) ==
              ([3,4],[1,0],"1/64",["1/16","1/2"],63 if finite else None), "momentum constants")
        bound = [Fraction(s)*10**8 for s in m["ratio_interval"]]
        check(all(v.denominator == 1 for v in bound), "momentum ratio denominator")
        token = f"theorem {decl} : checkTerminal {str(finite).lower()} {m['queries']} {m['nonnegative_branches']} {bound[0]} {bound[1]} = true"
        check(token in source, "momentum cross-format claim")
    for name in THEOREMS:
        text = (HERE / name).read_text()
        check(
            not re.search(r"\b(?:sorry|native_decide|axiom|unsafe)\b", text),
            "unexpected declaration",
        )


def expected(name):
    namespace, theorems = THEOREMS[name]
    return [f"'{namespace}.{t}' does not depend on any axioms" for t in theorems]


def source_hash(name):
    return hashlib.sha256((HERE / name).read_bytes()).hexdigest() + "  " + name


def kernel_options(name):
    stack_kib = {"Momentum.lean": 262144, "TwelveSupports.lean": 131072}
    options = ["--trust=0"]
    if name in stack_kib:
        options.extend(["-s", str(stack_kib[name])])
    return options


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--lean", default="lean", help="path to Lean 4.14.0")
    parser.add_argument(
        "--recorded",
        action="store_true",
        help="check stored audit and its source hashes",
    )
    args = parser.parse_args()
    bindings()
    if args.recorded:
        lines = (HERE / "axiom-audit.txt").read_text().splitlines()
        check("version 4.14.0," in lines[0], "recorded Lean version")
        expected_lines = [lines[0]]
        for name in THEOREMS:
            command = " ".join(["lean", *kernel_options(name), name])
            expected_lines.extend([source_hash(name), command, *expected(name)])
        check(lines == expected_lines, "stored kernel output, flags, or source hashes differ")
        print(
            f"Lean literals match the JSON inputs. Stored Lean 4.14.0 audit matches "
            f"{len(THEOREMS)} source hashes and {sum(len(ts) for _, ts in THEOREMS.values())} axiom-free declarations."
        )
        return
    binary = str(Path(args.lean).resolve()) if "/" in args.lean else args.lean
    version = subprocess.check_output(
        [binary, "--version"], cwd=HERE, text=True
    ).strip()
    check("version 4.14.0," in version, "use Lean 4.14.0")
    print(version, flush=True)
    for name in THEOREMS:
        options = kernel_options(name)
        out = subprocess.check_output([binary, *options, name], cwd=HERE, text=True)
        lines = out.splitlines()
        check(
            sorted(lines) == sorted(expected(name)),
            "unexpected kernel output for " + name,
        )
        print(source_hash(name), flush=True)
        print(" ".join(["lean", *options, name]), flush=True)
        print(out.rstrip(), flush=True)


if __name__ == "__main__":
    main()
