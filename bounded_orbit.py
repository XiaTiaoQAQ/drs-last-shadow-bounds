"""Exact coefficient identities for the bounded dyadic orbit criterion."""
from pathlib import Path
import json
from arithmetic import K, Poly, require


def verify(data):
    require(data["coordinate_order"] == ["x-y", "gamma*(grad_f(x)-grad_f(y))"], "basis")
    d, e = Poly([K(), K(1)]), Poly([K(1)])
    a, b = map(K, data["subgradient"])
    m = K(data["cocoercivity_multiplier"])
    # In one arbitrary coordinate, D=t, E=1. Homogeneity restores every E,
    # including E=0. This polynomial identity may be summed in every dimension.
    g = d*a + e*b
    require(d*d-g*g == m*d*e-e*e and m == K(2), "shadow subgradient square")
    u, v = map(K, data["reflected_input"])
    reflection = d*u + e*v
    require(d*d-reflection*reflection == 4*(d*e-e*e),
            "reflection difference from firm nonexpansiveness")
    rho, c = (K.read(data[name]) for name in ("rho", "original_C_max"))
    require((rho-1)*(rho-1)==K(2) and (rho-1).sign()>0, "positive silver root")
    require(c==2*rho-3 and (2-c).sign()>0, "original cap below two")
    s = Poly([K(), K(1)])
    seam = 1+s*(1/rho)
    require(seam*rho-s == Poly(rho) and rho.sign()>0, "all dyadic seam factors")


if __name__=="__main__":
    verify(json.loads((Path(__file__).parent/"certificates/bounded-orbit.json").read_text()))
    print("PASS: shadow subgradient, reflected proximal input, smoothness cap and all dyadic seam factors")
