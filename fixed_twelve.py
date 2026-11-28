"""Exact all-time check for the fixed twelve-dimensional Douglas--Rachford pair."""
from pathlib import Path
import json
from arithmetic import K, ONE, ZERO, ROOT, RHO, require, enclosure
from finite import Row, dot, sub, scaled

def positive_halfline(constant, linear, quadratic):
    """Check strict positivity at the minimum on the nonnegative half-line."""
    require(quadratic.sign() > 0 and constant.sign() > 0, "half-line endpoints")
    if linear.sign() < 0:
        require((4*constant*quadratic-linear*linear).sign()>0, "half-line interior minimum")
        return 1
    return 0

def audit(data):
    n, dim = 128, 12
    require(data["level"]==7 and data["dimension"]==dim and data["gamma"]=="1", "configuration")
    L, b, alpha = (K.read(data[key]) for key in ("L","terminal_fraction","incoming_first_slope"))
    require(L == K(457,0,250) and b == K(9,0,10) and alpha == K(1,0,4)
            and (2*RHO-3-L).sign()>0, "admissible parameters")
    den, hd = data["coordinate_denominator"], data["height_denominator"]
    require(all(type(d) is int and d>0 for d in (den,hd)), "denominators")
    def vector(row):
        require(len(row)==dim and all(type(t) is int for t in row), "spatial integers")
        return {j:K(t,0,den) for j,t in enumerate(row) if t}
    unit={0:ONE}
    # Index the original ruler sequence directly, independently of the recursive word builder.
    def ruler(i):
        return ONE+RHO**((i & -i).bit_length()-2)
    h=ruler(n)
    a=ONE/(b*h-ONE)
    w=[unit,*map(vector,data["W"]),scaled(-a,unit)]
    p=list(map(vector,data["P"]))
    require(len(w)==len(p)==len(data["A"])==len(data["B"])==n and a.sign()>0,"row counts")
    require(any(any(j>0 for j in row) for row in p), "transverse first subgradient")
    origin=Row({}, {}, ZERO)
    frows=[]; grows=[]
    for i,wi in enumerate(w):
        step=ruler(i+1)
        di=scaled(ONE/step, sub(wi,w[i+1])) if i<n-1 else scaled(b,wi)
        x=sub(wi,p[i]);y=sub(x,di);q=sub(di,p[i])
        require(q==sub(sub(scaled(2,x),wi),y),"second proximal identity")
        frows.append(Row(sub(x,scaled(ONE/L,p[i])),p[i],K(data["A"][i],0,hd)))
        grows.append(Row(y,q,K(data["B"][i],0,hd)))
        require(sub(wi,scaled(step,di))==w[(i+1)%n],"word and smallest seam closure")
    require(w[-1]==scaled(-a,unit) and di==scaled(-a*b,unit), "terminal geometry")
    inv=ONE/ROOT
    # (position coefficient, slope coefficient) along W(s)=e_1+s e_1.
    first=ONE-(ONE+ONE/L)*alpha,alpha
    second=ONE-inv-alpha,inv-alpha
    require(first[0]+(ONE+ONE/L)*first[1]==ONE and first[1]+second[1]==inv
            and second[0]+second[1]==ONE-2*alpha and ROOT*inv==ONE,
            "same second input and exact cancellation at first step")
    tests=interiors=local=0
    for rows,(dz,dp) in [(frows,first),(grows,second)]:
        require(dz.sign()>0 and dp.sign()>0,"increasing ray coordinate and curvature")
        for i,src in enumerate(rows):
            require(src.c.sign()>0 and src.v.sign()>0,"strict origin support")
            for j,target in enumerate(rows):
                if i!=j:
                    require((src.c+target.v-dot(src.p,target.z)).sign()>0,
                            f"local support {i},{j}")
                    local+=1
        base=rows[0]; quad=dz*dp/2
        for row in [origin,*rows[1:]]:
            # The two directed support inequalities are quadratic in s >= 0.
            b0=row.c+base.v-dot(row.p,base.z)
            b1=dz*(base.p.get(0,ZERO)-row.p.get(0,ZERO))
            c0=base.c+row.v-dot(base.p,row.z)
            c1=dp*(base.z.get(0,ZERO)-row.z.get(0,ZERO))
            interiors+=positive_halfline(b0,b1,quad)+positive_halfline(c0,c1,quad)
            tests+=2
        # Two arbitrary ray samples s,t have gap dz*dp*(t-s)^2/2.
    require(tests==512 and local==32512, "support count")
    # The zero plane is active in the first table at the terminal second shadow.
    # The quadratic correction vanishes there as well, so f(y_e) = 0 exactly.
    terminal_y = grows[-1].z
    require((frows[0].z[0] - terminal_y.get(0, ZERO)).sign() >= 0, "terminal hinge")
    for row in frows:
        require((row.c - dot(row.p, terminal_y)).sign() >= 0, "terminal zero first value")
    require(interiors == 0, "axial exposure of the incoming row")
    # A direct finite replay through increasing and decreasing seam depths audits the index convention.
    state=unit;post_scale=ONE
    for block in range(32):
        t=post_scale-ONE
        require(t.sign()>=0 and state==scaled(ONE+t,unit), "incoming ray")
        for j in range(n):
            hglobal=ruler(block*n+j+1)
            if j==0:
                d0=scaled(ONE/ROOT,sub(w[0],w[1]))
                dr=sub(d0,scaled(-t*inv,unit))
                require(sub(state,scaled(hglobal,dr))==w[1],"ray reset")
                state=w[1]
            elif j<n-1:
                require(state==w[j] and hglobal==ruler(j+1),"internal ruler word")
                state=sub(state,scaled(hglobal,scaled(ONE/ruler(j+1),sub(w[j],w[j+1]))))
            else:
                require(state==w[-1] and (hglobal-h).sign()>=0,"terminal input")
                state=sub(state,scaled(hglobal,di));post_scale=ONE+a*b*(hglobal-h)
                require(state==scaled(post_scale,unit),"seam identity")
    value=grows[-1].v
    require(value==K.read(data["terminal_g"]), "terminal height")
    level=data["all_dyadic_level"]
    require(type(level) is int and level>=7 and
            (4*RHO**level*value-ONE).sign()>0 and (ONE-4*RHO**(level-1)*value).sign()>=0,
            "first crossing certified by the nonsmooth height")
    return local,tests,interiors,level,value,second[0]*second[1]/2

if __name__=="__main__":
    path=Path(__file__).resolve().parent/"certificates/fixed-twelve.json"
    local,ray,inside,k,v,q=audit(json.loads(path.read_text()))
    print(f"d=12 fixed pair, {local} strict local comparisons, {ray} half-line polynomials, "
          f"{inside} internal minima. Fixed last shadow at every multiple of 128, with f=0. "
          f"Terminal g={v.a}/{v.d}. Every dyadic N >= {2**k} violates. "
          f"Post-dyadic quadratic coefficient {enclosure(q,11)}.")
