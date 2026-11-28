"""Rational storage certificates for constant-relaxation DRS in normalized physical time."""
import json
from fractions import Fraction as Q
from math import comb
from pathlib import Path
from arithmetic import require
from bernstein_box import Poly,variables,certify

def matrices(o):
    c=Q(183,100);qa,qb,cap=map(Q,(o['qa'],o['qb'],o['cap']))
    th=Q(o['theta']); require(0<th<1 and 0<=qa<qb<1 and cap>0 and qb*(1+cap)<1,'physical cell domain')
    H=[[[Q(u) for u in row] for row in h] for h in o['H']]
    ex=[tuple(v) for v in o['exps']]
    require(len(H)==len(ex) and len(set(ex))==len(ex),'storage coefficients')
    for (i,j),h in zip(ex,H):
        require(i>=-1 and j>=0 and len(h)==7 and all(len(r)==7 for r in h) and h==list(map(list,zip(*h))),'symmetric storage')
        if i==-1:
            require(all(not h[u][v] or (min(u,v)==0 and max(u,v) in (0,3,4,5,6)) for u in range(7) for v in range(7)),'initial storage vanishes at e=0')
    u,y,x=variables();q=qa+(qb-qa)*u;l=cap*y;b=q*l;t=x*(1-q-b);T=t+b
    qn=2*u-1;scale=max(Q(1,40),1-qa)
    Z=list(range(7));eo,do,po,A,D,P,g,U,V=range(9)
    # Entries below store coefficients of the scalar quadratic, not doubled cross entries.
    M={(a,j):Poly() for a in range(9) for j in range(a,9)}
    def put(dst,i,j,v):
        a,b=sorted((i,j));dst[a,b]=dst[a,b]+v
    def forms(i,j,v):put(M,i,j,v)
    forms(po,po,1/(2*c));forms(do,do,(1-th)/2);forms(do,V,1);forms(po,U,-1)
    forms(U,U,1-l/2);forms(V,V,1/c)
    for i,wi in [(po,1),(g,-1)]:
        for j,v in [(A,-1),(P,-q),(D,-q),(g,-q/c)]:
            forms(i,j,th*wi*v)
    denom=2-t-q
    # The discrete storage W0(q) + t P(t,q) is evaluated on the linear state dynamics.
    for (i,j),h in zip(ex,H):
        qf=qn**j
        if i<0:
            for v in Z:
                if h[0][v]:forms(do,v,2*h[0][v]*qf)
            if h[0][0]:forms(do,do,b*h[0][0]*qf)
            continue
        k=(T/scale)**i*qf
        delta=sum(comb(i+1,r)*t**(i+1-r)*b**(r-1) for r in range(1,i+2))*qf/(scale**i)
        for a in Z:
            for v in range(a,7):
                if h[a][v]:forms(a,v,(1 if a==v else 2)*h[a][v]*delta)
        for v in Z:
            if h[0][v]:forms(do,v,2*h[0][v]*T*k)
            for ctrl,src in ((U,1),(V,2)):
                if h[src][v]:forms(ctrl,v,2*h[src][v]*k)
        forms(do,do,b*T*k*h[0][0])
        forms(do,U,2*b*k*h[0][1]);forms(do,V,2*b*k*h[0][2])
    for key in M:M[key]=M[key]*T*denom
    for i,si in ((do,1),(po,-1),(D,-1),(P,1)):
        for j,z in ((do,q),(po,q),(eo,1)):forms(i,j,(1-th)*si*z*T)
    common=q*denom
    forms(U,U,common*(th*(1-l/2)-l/2))
    forms(V,V,common*(th-l/2)/c)
    for (i,j),h in zip(ex,H):
        if i<0:continue
        k=common*l*(T/scale)**i*(qn**j)
        for a,sr in ((U,1),(V,2)):
            for f,fr in ((U,1),(V,2)):
                forms(a,f,h[sr][fr]*k)
    # Terminal budget multiplied by q(1+q)^2. Coordinates are A, D, P, final f-gradient.
    # Substituting A = z - (1+q)D - 2q t/(1+q) preserves rank at small q.
    B={(a,j):Poly() for a in range(4) for j in range(a,4)}
    v=1+q
    terms=[[(0,v),(1,-v*v),(3,-2*q)],[(1,v)],[(2,v)]]
    zz=terms+terms+[[(3,v)]]
    put(B,0,0,v*v/2)
    put(B,2,2,q*v*v*(3+q)/(2*c))
    put(B,2,3,q*2*v*(c*q-1)/c)
    put(B,3,3,q*(2*v*v-4*c*q)/(2*c))
    put(B,1,1,-q*v*v*(1-th)*(1-q)/2)
    fix=q*v*v*th*(1-q)
    put(B,1,3,fix);put(B,1,2,-fix)
    put(B,2,2,fix/c);put(B,3,3,fix/c);put(B,2,3,-2*fix/c)
    for (i,j),h in zip(ex,H):
        k=-q*qn**j*(1 if i<0 else (1-q)*((1-q)/scale)**i)
        for a in Z:
            for j0 in Z:
                if h[a][j0]:
                    for row,z in zz[a]:
                        for col,w in zz[j0]:put(B,row,col,h[a][j0]*k*z*w)
    def flatten(A):
        return [v if a==j else v/2 for (a,j),v in A.items()]
    return flatten(M),flatten(B)

def verify_slice(data):
    M,B=matrices(data)
    replay_forms(data,M,B)
    return certify(M,9),certify(B,4,route=(0,))

def replay_forms(data,stage,edge):
    """Polarize the original unscaled difference quotient against the polynomial matrices."""
    qa,qb,cap,th=map(Q,[data['qa'],data['qb'],data['cap'],data['theta']]);c=Q(183,100)
    hs=[[[Q(a) for a in row] for row in H] for H in data['H']]
    for par in ((Q(2,7),Q(3,5),Q(1,3)),(Q(4,5),Q(1,4),Q(2,3))):
        zq,vl,x=par;q=qa+zq*(qb-qa);l=cap*vl;b=l*q;t=x*(1-q-b);T=t+b;r=2/(1+q)
        def W(t,z):
            return sum(((1 if i<0 else t*(t/max(Q(1,40),1-qa))**i)*(2*zq-1)**j)*
                       sum(hv*z[a]*z[f] for a,line in enumerate(H) for f,hv in enumerate(line) if hv and z[a] and z[f])
                       for (i,j),H in zip(data['exps'],hs))
        def cell(z):
            e,d,p,A,D,P,g,u,v=z;U=u/T;V=v/T
            F=p*p/(2*c)+(1-th)*d*d/2+T*(d*V-p*U)
            F+=T*(t*(1-l/2)+q*(th+l*(1-th-l)/2))*U*U+T*(t+q*(th+l/2))*V*V/c
            F+=(1-th)*(d-p-D+P)*(q*(d+p)+e)/(2-t-q)-th*(p-g)*(A+q*(P+D+g/c))
            nxt=[e+b*d,d+b*U,p+b*V,*z[3:7]]
            return T*(2-t-q)*(F+(W(T,nxt)-W(t,z[:7]))/b)
        def last(z):
            j,D,P,g=z;A=j-(1+q)*D-q*r*g
            B=j*j/(2*q)+((3+q)*P*P+2*r*(c*q-1)*P*g+(2-c*q*r*r)*g*g)/(2*c)
            B-=(1-th)*(1-q)*D*D/2
            B+=th*(1-q)*((g-P)*D+(P-g)**2/c)
            return q*(1+q)**2*(B-W(1-q,[A,D,P,A,D,P,g]))
        for n,polys,fun in [(9,stage,cell),(4,edge,last)]:
            entries=iter(sum(v*par[0]**i*par[1]**j*par[2]**k for (i,j,k),v in poly.items()) for poly in polys)
            unit=[[Q(i==j) for j in range(n)] for i in range(n)];diag=list(map(fun,unit))
            for i in range(n):
                for j in range(i,n):
                    val=diag[i] if i==j else (fun([a+b for a,b in zip(unit[i],unit[j])])-diag[i]-diag[j])/2
                    require(val==next(entries),'polarized physical matrix versus unscaled storage difference')

if __name__=='__main__':
    import sys
    for filename in sys.argv[1:]:
        data=json.loads(Path(filename).read_text())
        print(data['qa'],data['qb'],verify_slice(data),flush=True)

