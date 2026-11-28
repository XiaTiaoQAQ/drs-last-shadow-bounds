"""Symbolic, exact coefficient validation of a uniform adjacent-edge SOS for Algorithm 2."""
import json
from fractions import Fraction as Q
from pathlib import Path
from constant_uniform import Poly, Rat, zero, check

def variables():
    return [Rat(Poly({tuple(int(k==j) for k in range(3)):1})) for j in range(3)]

def audit_full_gram(n,l,C):
    from dual import setup
    m,s,_,edges=setup({"algorithm":"constant","N":n,"lambda":str(l),"L":str(C)})
    H=2*s;e=1/(s+1);B=s*e
    weights={}
    for table,sz in ((0,n+2),(1,n+1)):
        for i in range(1,n):
            u=i*l/H;rev=i*((i-1)*l+table)/H
            weights[table,0,i]=l/H
            weights[table,i,i+1]=u+rev
            weights[table,i+1,i]=rev
        weights[table,0,n]=1-(n-1)*l/H
    weights[0,n,0]=e;weights[0,0,n+1]=e;weights[0,n,n+1]=B
    vals=[]
    for t,sz in [(0,n+2),(1,n+1)]:
        vals.extend(weights.get((t,i,j),0) for i in range(sz) for j in range(sz) if i!=j and (t==0 or j!=0))
    gram=[[Q(0) for _ in range(m)] for _ in range(m)]
    gram[0][0]=1/(4*s)
    flow=[Q(0)]*(2*n+1)
    for a,(target,source,entries) in zip(vals,edges(),strict=True):
        check(a>=0,"nonnegative source weights")
        if target>=0:flow[target]+=a
        if source>=0:flow[source]-=a
        for i,j,k in entries:gram[i][j]+=a*k
    flow[n]+=1;flow[-1]+=1
    check(not any(flow),"full value cancellations")
    for j in range(m):
        for k in range(j,m):
            y=[Q(int(h==j)+int(h==k)) for h in range(m)]
            p=y[1:-1:2];d=[y[1+2*i]+y[2+2*i]-y[0]/H for i in range(n)];t=y[-1]
            r=H/(s+1)
            sos=(l*sum(d[:-1])+(s+1)*d[-1]+r*t)**2/2
            sos+=((3*s+1)*p[-1]**2+2*r*(C-s)*p[-1]*t+(2*s-C*r*r)*t*t)/(2*C)
            for i in range(1,n):
                dd=d[i]-d[i-1];dp=p[i]-p[i-1]
                sos+=l/(2*C)*(p[i-1]-i*C*dd)**2
                sos+=i*((i-1)*l*(2-l-C)/2+(2-l*(l+C))/2)*dd**2
                sos+=i*((i-1)*l/C+(l-2*C)/(2*C))*dp**2
            direct=H*(gram[j][j]+gram[j][k]+gram[k][j]+gram[k][k])
            check(sos==direct,"unrestricted primal Gram and completed squares")


def verify(data):
    check(data["algorithm"]==2 and data["conjecture"]=="5.1","target")
    check(data["region"]==["2*C <= l","C+l <= 2","l*(C+l) <= 2"],"coefficient conditions")
    l,C,i=variables()
    def U(j):return j*l
    def rf(j):return j*(j-1)*l
    def rg(j):return rf(j)+j
    # All edge coefficients below are multiplied by 2s.
    for u,R,shift in [(U,rf,0),(U,rg,1)]:
        s=C  # This identity holds for s independently of the proximal cap.
        X=2*s-(i-1)*l-shift
        zero(u(i)*X+l*R(i)-2*s*i*l,"axial moments")
    interior=l*(1-l/2)+(l-1)*U(i)/2+(l+1)*U(i-1)/2-l*(rg(i)-rg(i-1))/2
    zero(interior,"internal residual diagonal cancels")
    ad=i*((i-1)*l*(1-l/2)+1-l*l/2)
    ap=rf(i)/C+U(i)/(2*C)-i
    zero(ad-(1-l)*U(i)/2-(1-l/2)*rg(i),"residual difference energy")
    zero(ad-i*i*l*C/2-i*((i-1)*l*(2-l-C)/2+(2-l*(l+C))/2),"completed-square remainder")
    zero(ap-i*((i-1)*l/C+(l-2*C)/(2*C)),"slope difference energy")
    s=1+i*l
    zero(2*s-U(i)-(s+1),"terminal origin coefficient")
    zero((s+1)+(l+1)*U(i)/2+l*rg(i)/2-(s+1)*(s+1)/2,"terminal residual diagonal")
    # Exhaust all diagonal and off-diagonal entries of the local bilinear forms.
    # A scalar identity by polarization certifies the vector identity in any dimension.
    for f in range(4):
        for g in range(f,4):
            d,e,p,v=[Rat(int(j==f)+int(j==g)) for j in range(4)]
            dd=e-d;pp=v-p
            # w_{i+1}=w_i-l*d, and translated differences are independent of w_i.
            df=l*d+pp;dg=df+dd
            back=v*df+(e-v)*dg+pp*pp/(2*C)
            symf=pp*df+pp*pp/C
            symg=(dd-pp)*dg
            direct=U(i)*back+rf(i)*symf+rg(i)*symg
            diagonal=((l-1)*U(i)-l*rg(i))*d*d/2+((l+1)*U(i)+l*rg(i))*e*e/2
            zero(direct-diagonal-ad*dd*dd-ap*pp*pp+U(i)*p*dd,"local edge expansion")
    s,C,_=variables();r=2*s/(s+1)
    zero((s+1)+r+s*r-(3*s+1),"terminal p coefficient")
    zero(r+s*r-C*r*r-(2*s-C*r*r),"terminal t coefficient")
    det=(3*s+1)*(2*s-C*r*r)-r*r*(C-s)*(C-s)
    pol=Rat(0)
    for coeff,cpow,spow in data["terminal_determinant"]:
        t=Rat(Q(coeff))
        for _ in range(cpow):t=t*C
        for _ in range(spow):t=t*s
        pol+=t
    zero((s+1)*(s+1)*det-2*s*pol,"two-by-two terminal determinant")
    # s>=1 and C<=1 give the following strictly positive coefficient bounds.
    zero(5-2*C-2*C*C-(1+2*(1-C)*(C+2)),"coefficient of s")
    zero(7-2*C-(5+2*(1-C)),"coefficient of s squared")
    for n,ll,cc in [(1,Q(1),Q(1,2)),(3,Q(1,10),Q(1,20)),(6,Q(6,5),Q(7,15)),(9,Q(8,5),Q(9,5))]:
        audit_full_gram(n,ll,cc)
    for ls,cs in data["examples"]:
        ll,cc=Q(ls),Q(cs)
        check(0<cc and 2*cc<=ll and cc+ll<=2 and ll*(cc+ll)<=2,"sample domain")

if __name__=="__main__":
    verify(json.loads((Path(__file__).parent/"certificates/constant-adjacent.json").read_text()))
    print("PASS: uniform adjacent-edge completion, source moments, boundary matrix and coefficient signs")
