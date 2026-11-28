"""Exact global support proof for a dense block with an entry ray, an exit ray and private coordinates."""
from arithmetic import K, ONE, RHO, require
from finite import Row, dot, steps, scaled, sub, verify_table

def block_rows(data):
    n, d = data["prefix_queries"], data["dimension"]
    k = n.bit_length() - 1
    require(2 ** k == n and n >= 2 and d >= 2, "dense macro shape")
    L, a, b = (K.read(data[key]) for key in ("L", "a", "b"))
    require(data["gamma"] == "1" and L.sign() > 0 and (2*RHO-3-L).sign() > 0, "dense macro parameters")
    require(a.sign() > 0 and b.sign() > 0, "positive return")
    den, heights = data["coordinate_denominator"], data["height_denominator"]
    require(type(den) is int and type(heights) is int and min(den, heights) > 0, "scales")
    def row(v):
        require(len(v) == d and all(type(t) is int for t in v), "integer coordinate row")
        return {i:K(t,0,den) for i,t in enumerate(v) if t}
    w = [{0:ONE}, *map(row, data["W"]), {1:-a}]
    p = list(map(row, data["P"]))
    require(len(w)==len(p)==len(data["A"])==len(data["B"])==n, "array lengths")
    hs = steps(k)
    tables = [[], []]
    for i in range(n):
        di = scaled(ONE/hs[i],sub(w[i],w[i+1])) if i+1 < n else scaled(b,w[i])
        x = sub(w[i],p[i])
        y = sub(x,di)
        tables[0].append(Row(sub(x,scaled(ONE/L,p[i])),p[i],K(data["A"][i],0,heights)))
        tables[1].append(Row(y,sub(di,p[i]),K(data["B"][i],0,heights)))
    return k,d,L,a,b,tables

def check(data):
    k, d, L, a, b, tables = block_rows(data)
    anchor, P, cap, adjacent = (data[v] for v in ("anchor_level","period","remote_threshold","adjacent_threshold"))
    require(all(type(v) is int for v in (anchor,P,cap,adjacent)) and min(anchor,cap,adjacent)>0, "integer thresholds")
    require(P>=2**anchor+1, "remote overlaps follow a complete growth window")
    def eta(j):
        return a*(b*(1+RHO**(k+j-1))-1)
    require(eta(0).sign()>0, "smallest seam")
    def nu(i):
        return (i & -i).bit_length()-1
    anchor_size=2**anchor
    v = ONE
    minimum = ONE
    for i in range(1,anchor_size+1):
        v *= eta(nu(i))
        if i<anchor_size and (v-minimum).sign()<0:
            minimum = v
    require((v-1).sign()>0 and (v*minimum-cap).sign()>=0, "every long window reaches the remote threshold")
    bridges=[]
    j=0
    while (eta(j)-adjacent).sign()<0:
        bridges.append(eta(j))
        j+=1
    def component(vector,j):
        return vector.get(j,K())
    for table in tables:
        verify_table(table)
        require(all(r.v.sign()>0 and r.c.sign()>0 for r in table),"positive origin margins")
        for src in table:
            p0,p1=component(src.p,0),component(src.p,1)
            for dst in table:
                # At nonzero lag, only same orientation, forward anchor, or reverse anchor can overlap.
                same=dot(src.p,dst.z)
                fw=p1*component(dst.z,0);bw=p0*component(dst.z,1)
                for coef in (same,fw,bw):
                    require((cap*dst.v-coef).sign()>=0 and (cap*src.c-coef).sign()>=0,"remote threshold")
                require((adjacent*dst.v-fw).sign()>=0 and (adjacent*src.c-bw).sign()>=0,"deep adjacent seam")
                for r in bridges:
                    r2=r*r
                    require((src.c+r2*dst.v-r*fw).sign()>=0 and (r2*src.c+dst.v-r*bw).sign()>=0,"adjacent support")
    j0=data["first_certified_doublings"];u=ONE
    require(type(j0) is int and j0>=0, "starting level")
    for j in range(j0):
        u=eta(j)*u*u
    B=tables[1][-1].v
    require((u-1).sign()>0 and (eta(j0)-1).sign()>0 and (4*RHO**(k+j0)*u*u*B-1).sign()>0,"persistent dyadic crossing")
    return (d-1)*P,2**(k+j0),len(bridges)
