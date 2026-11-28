"""Exact replay of a closed, nonstationary cycle of a truncated silver word."""
from pathlib import Path
import json
from arithmetic import K, ONE, ZERO, RHO, enclosure, require
from finite import Row, dot, scaled, steps, sub

def absolute(x):
    return -x if x.sign() < 0 else x

def audit(data, closed=True):
    level, dim = data["level"], data["dimension"]
    require(type(level) is int and level >= 1 and type(dim) is int and 1 <= dim <= 12, "block dimensions")
    n = 2**level
    L, b, radius = (K.read(data[k]) for k in ("L", "terminal_fraction", "neighborhood_radius"))
    require(data["gamma"] == "1" and L.sign() > 0 and (2*RHO-3-L).sign() > 0, "conjecture parameter")
    require(b.sign() > 0 and (ONE-b).sign() > 0 and radius.sign() > 0, "return and perturbation")
    den, hd = data["coordinate_denominator"], data["height_denominator"]
    require(all(type(t) is int and t > 0 for t in (den, hd)), "integer denominators")
    def vector(v):
        require(len(v) == dim and all(type(t) is int for t in v), "rational coordinates")
        return {j: K(t,0,den) for j,t in enumerate(v) if t}
    first, second = [], []
    hs = steps(level+1)
    h = ONE + RHO**(level-1)
    require(hs[n-1] == h and b*h != ONE, "first seam")
    unit = {0: ONE}
    a = ONE/(h*b-ONE)
    require(a.sign()>0, "positive return")
    w = [unit, *map(vector,data["W"])]
    if closed:
        w.append(scaled(-a,unit))
    p = list(map(vector,data["P"]))
    require(len(w) == len(p) == len(data["A"]) == len(data["B"]) == n, "cycle row count")
    for i in range(n):
        u = w[i]
        if i == n-1:
            d = scaled(b,u)
            v = sub(u,scaled(hs[i],d))
            if closed:
                require(v == unit,"closure of the actual step")
        else:
            v = w[i+1]
            d = scaled(ONE/hs[i],sub(u,v))
        if i == n-1:
            require(d == scaled(b,u) and d, "nonzero terminal residual")
        x = sub(u,p[i])
        y = sub(x,d)
        q = sub(d,p[i])
        require(q == sub(sub(scaled(2,x),u),y) and sub(u,scaled(hs[i],d)) == v, "query and update")
        first.append(Row(sub(x,scaled(ONE/L,p[i])),p[i],K(data["A"][i],0,hd)))
        second.append(Row(y,q,K(data["B"][i],0,hd)))
    count = 0
    for table in (first, second):
        for i,target in enumerate(table):
            require(target.c.sign() > 0, "strict support against the origin")
            own = target.v - radius*sum((absolute(z) for z in target.p.values()), ZERO)
            require(own.sign() > 0, "positive height on the perturbation ball")
            for j,src in enumerate(table):
                if i==j:
                    continue
                gap = src.c + target.v - dot(src.p,target.z)
                slope_difference = sub(target.p,src.p)
                buffer = radius*sum((absolute(z) for z in slope_difference.values()),ZERO)
                require((gap-buffer).sign() > 0, f"strict exposed faces {i},{j}")
                count += 1
    if not closed:
        sq=dot(v,v)
        require((sq-K(109,0,100)).sign()>0,"post-bridge expansion")
        return n,dim,radius,sq,second[-1].v,count
    deeper = ONE + RHO**level
    expanded = sub(w[-1],scaled(deeper,d))
    scale = a*(b*deeper-ONE)
    require(expanded == scaled(scale,unit) and (scale-RHO).sign() > 0, "canonical second seam")
    return n,dim,radius,scale,second[-1].v,count

if __name__ == "__main__":
    source=Path(__file__).resolve().parent/"certificates/fixed-twelve.json"
    n,d,r,s,v,ct=audit(json.loads(source.read_text()))
    print(f"Periodic {n}-step word, dimension {d}, {ct} strict off-diagonal gaps. "
          f"Radius {r.a}/{r.d}. Canonical post-{2*n} norm {enclosure(s,9)}. "
          f"Terminal nonsmooth height {enclosure(v,18)}.")
