"""An all-time proof for a fixed ring with a separate signed period for each private axis."""
from fractions import Fraction
from functools import reduce
from math import gcd, lcm
from pathlib import Path
import hashlib
import json

from arithmetic import K, ONE, RHO, ZERO, require
from dense_ring import block_rows, check as anchor_check
from finite import dot

UNIT = 1 << 144


def orthogonal_axes(seeds):
    axes = []
    for seed in seeds:
        require(len(seed) == len(seeds) and all(type(x) is int for x in seed), "integer seed")
        w = list(map(Fraction, seed))
        for u, n2 in axes:
            coefficient = sum(a*b for a,b in zip(w,u)) / n2
            w = [a-coefficient*b for a,b in zip(w,u)]
        den = lcm(*(x.denominator for x in w))
        u = [int(x*den) for x in w]
        common = reduce(gcd, u, 0)
        require(common > 0, "linearly independent basis seeds")
        u = [x//common for x in u]
        axes.append((u, sum(x*x for x in u)))
    require(all(sum(x*y for x,y in zip(u,v))==0
                for i,(u,_) in enumerate(axes) for v,_ in axes[:i]), "orthogonality")
    return axes


def components(x, axes, dual):
    entries = [x.get(0,ZERO), x.get(1,ZERO)]
    for u, n2 in axes:
        # Both components stay of moderate size after a power-of-two rescaling.
        h = 1 << (n2.bit_length()//2)
        prod = sum((x.get(i+2,ZERO)*c for i,c in enumerate(u)), ZERO)
        entries.append(prod*h/n2 if dual else prod/h)
    return [a.floor_scaled(UNIT) for a in entries]


def colliding(lag, public, private):
    terms = [(i,j,1) for i in range(2) for j in range(2) if (lag+j-i)%public==0]
    for i,p in enumerate(private,2):
        if lag%abs(p)==0:
            sign = -1 if p<0 and (lag//abs(p))%2 else 1
            terms.append((i,i,sign))
    return terms


def upper_cross(p, z, terms):
    total = 0
    for i,j,sign in terms:
        a,b=p[i],z[j]
        u=a*b
        # [a,a+1] and [b,b+1] enclose the two components in units of 1/UNIT.
        total+=sign*u+max(0,sign*a,sign*b,sign*(a+b+1))
    return total


def verify(data, base, base_bytes):
    require(data["template"]=="fixed-anchor.json" and
            hashlib.sha256(base_bytes).hexdigest()==data["template_sha256"], "base template hash")
    _, first, _ = anchor_check(base)  # also proves local and shared-tag adjacent inequalities
    k, d, _, a, b, tables = block_rows(base)
    pv=data["public_period"]; ps=data["signed_private_periods"]
    require(type(pv) is int and pv>=3 and len(ps)==d-2 and
            all(type(p) is int and abs(p)>=2 for p in ps), "periods")
    axes=orthogonal_axes(data["basis_seeds"])
    require(len(axes)==d-2, "basis dimension")
    B,cap=data["remote_length"],data["remote_scale"]
    require(type(B) is int and B>=4 and B&(B-1)==0 and type(cap) is int and cap>0,"remote constants")
    def nu(i):
        return (i&-i).bit_length()-1
    def eta(h):
        return a*(b*(1+RHO**(k+h-1))-1)
    lows=[ONE]
    for t in range(1,B+1):
        lows.append(lows[-1]*eta(nu(t)))
    require((lows[-1]-1).sign()>0 and all((lows[-1]*x-cap).sign()>=0 for x in lows[:-1]),
            "all windows of length at least B dominate cap")
    def window_enclosures(n):
        bits=B.bit_length()-1
        out=set()
        for s0 in range(B):
            counts=[(s0+n)//(1<<h)-s0//(1<<h) for h in range(bits+1)]
            r=ONE
            for h in range(bits):
                r*=eta(h)**(counts[h]-counts[h+1])
            if counts[-1]==0:
                if (r-cap).sign()<0:out.add(r.floor_scaled(UNIT))
            else:
                require(counts[-1]==1,"at most one deep seam")
                h=bits
                while (r*eta(h)-cap).sign()<0:
                    out.add((r*eta(h)).floor_scaled(UNIT));h+=1
        return out
    scales={}; tested=0; exceptional=0
    for table in tables:
        pcoords=[components(row.p,axes,False) for row in table]
        zcoords=[components(row.z,axes,True) for row in table]
        # All embeddings are isometries, so Cauchy--Schwarz controls every distant pair.
        require(all((ONE-dot(row.p,row.p)).sign()>=0 and (ONE-dot(row.z,row.z)).sign()>=0 and
                    (cap*row.c-ONE).sign()>=0 and (cap*row.v-ONE).sign()>=0 for row in table),
                "uniform far-field products")
        costs=[row.c.floor_scaled(UNIT)*UNIT for row in table]
        heights=[row.v.floor_scaled(UNIT)*UNIT for row in table]
        for n in range(2,B):
            low=lows[n].floor_scaled(UNIT)
            for direction in (1,-1):
                terms=colliding(direction*n,pv,ps)
                if not terms:continue
                for i,p in enumerate(pcoords):
                    for j,z in enumerate(zcoords):
                        cross=upper_cross(p,z,terms)
                        tested+=1
                        c,v=costs[i],heights[j]
                        if direction<0:c,v=v,c
                        # c/r+v*r is bounded below by 2 sqrt(c v) for every r>0.
                        if cross<=0 or cross*cross<=4*c*v:continue
                        if v*low*low>=c*UNIT*UNIT and c*UNIT*UNIT+v*low*low>=cross*low*UNIT:continue
                        if n not in scales:scales[n]=window_enclosures(n)
                        for u in scales[n]:
                            # r in [u/UNIT,(u+1)/UNIT]. Bound the three terms of c+v*r^2-cross*r.
                            require(c*UNIT*UNIT+v*u*u>=cross*(u+1)*UNIT,
                                    f"short-window support n={n}, direction={direction}, rows={i},{j}")
                        exceptional+=1
    return pv+sum(abs(p) for p in ps),first,tested,exceptional


def audit(root=None):
    root=root or Path(__file__).resolve().parent/"certificates"
    data=json.loads((root/"colored-ring.json").read_bytes())
    base=(root/"fixed-anchor.json").read_bytes()
    return verify(data,json.loads(base),base)


if __name__=="__main__":
    print("PASS: dimension, first dyadic, overlapping directed pairs, discrete checks",audit())
