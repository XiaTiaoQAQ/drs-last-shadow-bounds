"""Standalone integer reconstruction of the twelve-dimensional silver example.

Run with python3 -B -S independent_twelve.py [fixed-twelve.json].
No imports from the other checkers. A pair (u,v) represents u+v sqrt(2).
"""
import json
import math
import sys
from fractions import Fraction
from pathlib import Path


def must(test, message):
    if not test:
        raise ValueError(message)


def plus(x, y):
    return x[0]+y[0], x[1]+y[1]


def minus(x, y):
    return x[0]-y[0], x[1]-y[1]


def times(x, y):
    a, b = x
    c, d = y
    return a*c+2*b*d, a*d+b*c


def scale(a, x):
    return a*x[0], a*x[1]


def inverse(x):
    norm = x[0]**2-2*x[1]**2
    return Fraction(x[0], norm), Fraction(-x[1], norm)


def sign(x):
    a, b = x
    if b < 0:
        return -sign((-a, -b))
    if a >= 0 or not b:
        return (a > 0 or b > 0) - (a < 0)
    delta = 2*b*b-a*a
    return (delta > 0)-(delta < 0)


def dot(x, y):
    real = imag = 0
    for (a, b), (c, d) in zip(x, y, strict=True):
        real += a*c+2*b*d
        imag += a*d+b*c
    return real, imag


def combine(x, y, multiplier):
    return [plus(u,times(multiplier,v)) for u,v in zip(x,y,strict=True)]


def audit(cfg):
    n, dim = 128, 12
    must((cfg["level"],cfg["dimension"],cfg["gamma"],cfg["L"],cfg["terminal_fraction"],
          cfg["incoming_first_slope"])==(7,12,"1","457/250","9/10","1/4"),"input parameters")
    rho=(1,1)
    signs=[(1,0)]
    for _ in range(max(26,cfg["all_dyadic_level"])):
        signs.append(times(signs[-1],rho))
    # Construct the word by concatenation, using the previous word twice.
    word=[]
    for k in range(8):
        bridge=plus((1,0), inverse(rho) if k==0 else signs[k-1])
        word=word+[bridge]+word
    h=word[n-1]
    beta=Fraction(9,10)
    a=inverse(minus(scale(beta,h),(1,0)))
    M0=cfg["coordinate_denominator"]
    M1=cfg["height_denominator"]
    must(all(type(v) is int and v>0 for v in (M0,M1)), "coordinate scales")
    def vec(row):
        must(len(row)==dim and all(type(v) is int for v in row),"coordinate row")
        return [(Fraction(v,M0),0) for v in row]
    e=[(1,0)]+[(0,0)]*(dim-1)
    w=[e,*map(vec,cfg["W"]),[scale(-1,times(a,u)) for u in e]]
    p=list(map(vec,cfg["P"]))
    must(len(w)==len(p)==len(cfg["A"])==len(cfg["B"])==n,"row dimensions")
    tables=[[],[]]
    for j in range(n):
        following=w[(j+1)%n]
        delta=[times(inverse(word[j]), minus(u,v)) for u,v in zip(w[j],following,strict=True)]
        if j+1==n:
            must(delta==[scale(beta,y) for y in w[-1]],"closed seam residual")
        x=combine(w[j],p[j],(-1,0))
        y=combine(x,delta,(-1,0))
        q=[minus(u,v) for u,v in zip(delta,p[j],strict=True)]
        tables[0].append((combine(x,p[j],(Fraction(-250,457),0)),p[j],Fraction(cfg["A"][j],M1)))
        tables[1].append((y,q,Fraction(cfg["B"][j],M1)))
    den=M1
    for tab in tables:
        for z,g,_ in tab:
            for x,y in z+g:
                den=math.lcm(den,x.denominator,y.denominator)
    def intvec(v):
        return [(int(x*den),int(y*den)) for x,y in v]
    local=axial=0
    for table_index, tab in enumerate(tables):
        rows=[]
        for z,g,height in tab:
            z,g=intvec(z),intvec(g)
            val=(int(den**2*height),0)
            cost=minus(dot(z,g),val)
            must(sign(val)>0 and sign(cost)>0,"strict origin support")
            rows.append((z,g,val,cost))
        z0,g0,_,_=rows[0]
        if table_index == 0:
            terminal_point = intvec(tables[1][-1][0])
            must(sign(minus(z0[0], terminal_point[0])) >= 0, "terminal hinge at zero")
            must(all(sign(minus(c, dot(g, terminal_point))) >= 0 for _,g,_,c in rows),
                 "zero first value at the terminal second shadow")
        for i,(z,g,val,c) in enumerate(rows):
            for j,(zz,gg,vv,cc) in enumerate(rows):
                if i!=j:
                    must(sign(minus(plus(c,vv),dot(g,zz)))>0,f"support {i}/{j}")
                    local+=1
        # The incoming row has both the largest axial position and the largest
        # axial slope. Its added quadratic vanishes at every old point.
        for z,g in [(r[0][0],r[1][0]) for r in rows[1:]]+[((0,0),(0,0))]:
            must(sign(minus(z0[0],z))>=0 and sign(minus(g0[0],g))>=0,"ray exposure")
            axial+=2
    one=(1,0)
    hshort=word[0]
    eta=inverse(hshort)
    alpha=Fraction(1,4)
    # First-table point and slope derivatives, then second-table derivatives.
    zf=(1-(1+Fraction(250,457))*alpha,0)
    zg=minus((1-alpha,0),eta)
    qg=minus(eta,(alpha,0))
    must(all(sign(t)>0 for t in (zf,(alpha,0),zg,qg)),"positive axial slopes")
    must(times(hshort,plus((alpha,0),qg))==one,"first-step reset")
    must(plus(zg,qg)==(1-2*alpha,0),"second proximal reflection")
    val=tables[1][-1][2];k=cfg["all_dyadic_level"]
    must(val==Fraction(cfg["terminal_g"]) and sign(minus(scale(4*val,signs[k]),one))>0
         and sign(minus(scale(4*val,signs[k-1]),one))<=0,"positive dyadic gap")
    must((local,axial)==(32512,512),"exact coverage")
    return den,local,axial,k,val


if __name__=="__main__":
    path=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parent/"certificates/fixed-twelve.json"
    m,p,a,k,v=audit(json.loads(path.read_text()))
    print(f"Independent integer replay: {p} strict ordered supports, {a} axial comparisons. "
          f"Common coordinate denominator {m}. Exact terminal F={v}. All dyadic N >= {2**k}.")
