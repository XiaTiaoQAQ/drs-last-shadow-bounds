"""Exact coefficient certificates for the all-horizon underrelaxed DRS theorem."""
from fractions import Fraction as F
import json
from pathlib import Path


def check(test, label):
    if not test:
        raise ValueError(label)


# Sparse polynomials in three nonnegative indeterminates. Clearing positive
# denominators reduces universal rational inequalities to coefficient signs.
class Poly(dict):
    def __init__(self, v=0):
        if isinstance(v, dict):
            super().__init__((k,a) for k,a in v.items() if a)
        else:
            super().__init__({(0,0,0):v} if v else {})
    def __add__(self, other):
        if not isinstance(other,Poly):other=Poly(other)
        val=self.copy()
        for k,a in other.items():val[k]=val.get(k,0)+a
        return Poly(val)
    __radd__=__add__
    def __neg__(self):return Poly({k:-a for k,a in self.items()})
    def __sub__(self,q):return self+(-q)
    def __rsub__(self,q):return -self+q
    def __mul__(self,other):
        if not isinstance(other,Poly):other=Poly(other)
        val={}
        for i,x in self.items():
            for j,y in other.items():
                k=(i[0]+j[0],i[1]+j[1],i[2]+j[2]);val[k]=val.get(k,0)+x*y
        return Poly(val)
    __rmul__=__mul__


class Rat:
    def __init__(self,n=0,d=1):
        self.n=n if isinstance(n,Poly) else Poly(n)
        self.d=d if isinstance(d,Poly) else Poly(d)
    def __add__(self,z):
        if not isinstance(z,Rat):z=Rat(z)
        return Rat(self.n*z.d+z.n*self.d,self.d*z.d)
    __radd__=__add__
    def __neg__(self):return Rat(-self.n,self.d)
    def __sub__(self,z):return self+(-z)
    def __rsub__(self,z):return -self+z
    def __mul__(self,z):
        if not isinstance(z,Rat):z=Rat(z)
        return Rat(self.n*z.n,self.d*z.d)
    __rmul__=__mul__
    def __truediv__(self,z):
        if not isinstance(z,Rat):z=Rat(z)
        return Rat(self.n*z.d,self.d*z.n)
    def __rtruediv__(self,z):return Rat(z)*Rat(self.d,self.n)


def zero(q,label):
    check(not q.n and bool(q.d),label)


def nonnegative(q,label):
    check(q.d.get((0,0,0),0)>0 and all(v>=0 for v in q.d.values())
          and all(v>=0 for v in q.n.values()),label)


def weights():
    X=[Rat(Poly({tuple(int(i==j) for j in range(3)):1})) for i in range(3)]
    # l=1/(1+z) covers (0,1], including the closed right endpoint.
    l=1/(1+X[2])
    for end in (False,True):
        i=(2+X[0]) if end else (1+X[0])
        N=i if end else i+1+X[1]
        s=1+(N-1)*l;v=1+(2*N-1)*l
        y=2*s-1-(i-1)*l;x=y+1
        T=s if end else i*l;T0=(i-1)*l
        A,B=T/y,T/x;Am,Bm=T0/(y+l),T0/(x+l)
        al=A-Am;be=B-Bm;delta=A-B;Dm=Am-l*(Am-Bm)
        Di=B if end else A-l*delta
        a1=l/(v-l)
        zero(al*y-Am*l-(T-T0),"Huber g-slope balance")
        zero(be*x-Bm*l-(T-T0),"Huber f-slope balance")
        # Twice the row sum of S_g minus the rank-one term.
        rows=2*A+l*((i-1)*al+1-A)+(l-1)*Am-l*al/a1
        if not end:rows+=(l-1)*A
        zero(rows-al,"graph Laplacian row sum")
        if end:
            zero(A-1,"last nonsmooth flow")
            zero(B-s/(s+1),"last smooth flow")
            zero(al-(1+l)/(1+N*l),"terminal g-weight")
        else:
            zero(al-v*l/(y*(y+l)),"interior g-weight")
            zero(be-(v+1)*l/(x*(x+l)),"interior f-weight")
            nonnegative(al/a1-1-(i-1)*l/(2*N),"ordered edge margin")
        for name,z in (("alpha",al),("beta",be)):
            nonnegative(z-l/(3*N),name+" lower")
            nonnegative(3/(l*N)-z,name+" upper")
        for z,name in ((B-i*l/(3*N),"B lower"),(i/N-A,"A upper"),
                       (delta,"delta positive"),(1/(l*N)-delta,"delta upper"),
                       (B-delta,"delta versus B"),(2*B-Di,"D versus B"),
                       (i/N-Di,"D upper"),(delta-(Am-Bm),"delta monotone"),
                       (3/(l*l*N*N)-delta+(Am-Bm),"delta first difference")):
            nonnegative(z,name)
        for z,name in ((Di-Am,"D_i-A_prev"),(Dm-A,"D_prev-A_i")):
            nonnegative(4/(l*N)-z,name+" plus")
            nonnegative(4/(l*N)+z,name+" minus")


def local_expansion():
    # Symbolic scalar, homogeneous quadratic forms are identities in arbitrary
    # real inner-product spaces by polarization. X,Y,Z are formal variables.
    X,Y,_=[Rat(Poly({tuple(int(i==j) for j in range(3)):1})) for i in range(3)]
    # Test each independent vector independently via diagonal evaluations and
    # each pair by polarization. The coefficients are polynomials in l.
    l=X;C=1+Y
    for aa in ((0,1),(1,1),(1,0)):
        A,B=aa
        for n0 in range(7):
            for n1 in range(n0,7):
                U,d,old,p,pp,t,_=[Rat(int(n0==i)+int(n1==i)) for i in range(7)]
                q=d-p
                # Origin rows at one query. The previous prefix is U.
                w=-l*U;x=w-p;y=x-d
                direct=A*q*(-y)+B*p*(-x)+B*p*p/(2*C)
                parts=A*d*(l*U+d)+(B-A)*p*p+(B-A)*l*p*U+B*p*p/(2*C)
                zero(direct-parts,"origin row expansion")
                change=p-pp
                adjacent=q*(d+(l-1)*old+change)*A+B*(p*(l*old+change)+change*change/(2*C))
                parts=A*(d*d+(l-1)*d*old)+(B-A)*p*change+(l*B+(1-l)*A)*p*old-A*pp*d+B*change*change/(2*C)
                zero(adjacent-parts,"adjacent row expansion")
                # The two origin arrows involving p_N and the two last t arrows.
                lhs=A*(-p*x+p*p/C-t*y+t*t/(2*C))+B*(t*d+(t-p)*(t-p)/(2*C))
                rhs=A*(p*p+t*p+l*p*U+t*(l*U+d))+B*t*d+(A*(2*p*p+t*t)+B*(t-p)*(t-p))/(2*C)
                zero(lhs-rhs,"last row expansion")


def estimates(data):
    check((data["algorithm"],data["conjecture"],data["relaxation_upper"],
           data["power"])==(2,"5.1",1,10),"parameter convention")
    V,m,u,p,t=[data[k] for k in ("deviation_energy","late_mean","prefix_mean",
                                  "terminal_slope","terminal_gradient")]
    check(192+24<=V and 15**2>=V,"late-subset energy")
    # sqrt(2)<=10/7, sqrt(3)<=26/15, sqrt(6)<=5/2, sqrt(8)<=3.
    check(100>=2*49 and 26**2>=3*15**2 and 25>=4*6,"rational radicals")
    check(F(5,2)+3*F(10,7)*15<=m,"weighted mean")
    check(m+F(10,7)*15<=u,"prefix average")
    check(24<=p*p and p+F(10,7)<=t,"end slopes")
    vals=data["mixed_terms"]
    check((2*F(10,7)+4*F(26,15))*15<=vals[0],"adjacent deviations")
    check(m*(4*F(26,15)+p+t)<=vals[1],"adjacent constant component")
    check(3*u*F(26,15)<=vals[2],"prefix correction")
    check(u*(p+t)<=vals[3],"endpoint correction")
    check(10+2+1==data["quadratic_loss"],"pure slope losses")
    bound=data["mixed_bound"]
    check(sum(vals)<=bound and F(data["cap_denominator"],2)>
          data["quadratic_loss"]+F(bound**2,4),"positive last square")


def direct_examples(data):
    # An independent assembler takes the original proximal interpolation
    # edges, with no use of the reduced graph form, and performs rational LDL.
    from dual import verify as direct
    for n,l in ((2,F(1,7)),(5,F(1)),(13,F(5,8))):
        s=1+(n-1)*l
        times=[0]+[i*l for i in range(1,n)]+[s]
        B=[F(0)]+[times[i]/(2*s-(i-1)*l) for i in range(1,n+1)]
        A=[F(0)]+[times[i]/(2*s-(i-1)*l-1) for i in range(1,n+1)]
        e=1/(s+1)
        edges={}
        for name,U in (("f",B),("g",A)):
            for i in range(1,n+1):
                edges[name,0,i]=U[i]-U[i-1]
                if i>1:edges[name,i-1,i]=U[i-1]
        edges["f",0,n]+=e
        edges["f",n,0]=e
        edges["f",0,n+1]=e
        edges["f",n,n+1]=B[n]
        weights=[edges.get((name,i,j),0)
                 for name,m in (("f",n+2),("g",n+1)) for i in range(m)
                 for j in range(m) if i!=j and (name=="f" or j!=0)]
        params={"algorithm":"constant","lambda":str(l),"N":n,
                "L":str(l**data["power"]/data["cap_denominator"]),"weights":weights}
        direct(params)


def verify(data):
    weights()
    local_expansion()
    estimates(data)
    direct_examples(data)
    return True


if __name__=="__main__":
    path=Path(__file__).resolve().parent/"certificates/constant-underrelaxed.json"
    verify(json.loads(path.read_text()))
    print("Underrelaxed all-horizon certificate: symbolic weight signs, graph row sums, local Gram identities and uniform constants PASS.")
