"""Two-query endpoint identities and rational interval signs at the golden ratio."""
from fractions import Fraction as Q
from math import isqrt
from pathlib import Path
import json
from arithmetic import require
from constant_finite_range import weights,combine
from constant_prefix import positive

class Golden:
    """A + B r reduced by r^2 = r+1. All signs use rational isolating intervals."""
    def __init__(self,a=0,b=0):
        if isinstance(a,Golden):self.a,self.b=a.a,a.b
        else:self.a,self.b=Q(a),Q(b)
    def __add__(self,x):
        z=Golden(x);return Golden(self.a+z.a,self.b+z.b)
    __radd__=__add__
    def __neg__(self):return Golden(-self.a,-self.b)
    def __sub__(self,x):return self+(-x)
    def __rsub__(self,x):return -self+x
    def __mul__(self,x):
        z=Golden(x);q=self.b*z.b
        return Golden(self.a*z.a+q,self.b*z.a+self.a*z.b+q)
    __rmul__=__mul__
    def __truediv__(self,x):
        z=Golden(x);norm=z.a*z.a+z.a*z.b-z.b*z.b
        return self*Golden((z.a+z.b)/norm,-z.b/norm)
    def __rtruediv__(self,x):return Golden(x)/self
    def __pow__(self,n):
        if n==0:return Golden(1)
        z=self**(n//2);return z*z*(self if n%2 else 1)
    def __bool__(self):return bool(self.a or self.b)
    def __eq__(self,x):
        z=Golden(x);return self.a==z.a and self.b==z.b
    def sign(self):
        if not self.b:return (self.a>0)-(self.a<0)
        bits=8
        while True:
            s=1<<bits;v=isqrt(5*s*s)
            left=self.a+self.b*Q(s+v,2*s);right=left+self.b*Q(1,2*s)
            if min(left,right)>0:return 1
            if max(left,right)<0:return -1
            bits*=2
    def __lt__(self,x):return (self-x).sign()<0
    def __le__(self,x):return (self-x).sign()<=0
    def __gt__(self,x):return (self-x).sign()>0
    def __ge__(self,x):return (self-x).sign()>=0
    def __float__(self):return float(self.a)+float(self.b)*(1+5**.5)/2
    def dump(self):return [str(self.a),str(self.b)]
R=Golden(0,1);C=Q(183,100)

def unpack(v):
    a,b,c,d,u,t,g=v
    return [([[0,a,b],[c,0,d]],[u,0,t]),([[0,g]],[])]

def evaluate(l,v):
    h=Golden(l);n=2;s=1+h
    W=[weights(n,h,t,unpack(v)[t]) for t in (0,1)]
    # Full coordinates w1,p1,p2,d1,d2,t.
    z0=[Golden(0)]*6
    def unit(i):row=z0.copy();row[i]=Golden(1);return row
    def sub(a,b):return [x-y for x,y in zip(a,b)]
    p1,p2,d1,d2,t=map(unit,range(1,6));w=unit(0)
    w2=sub(w,[h*x for x in d1]);x1=sub(w,p1);x2=sub(w2,p2);y1=sub(x1,d1);y2=sub(x2,d2)
    M=[[Golden(0) for _ in w] for _ in w];M[0][0]=(s+1)/2
    for f,sl,pts in [(0,[z0,p1,p2,t],[z0,x1,x2,y2]),(1,[z0,sub(d1,p1),sub(d2,p2)],[z0,y1,y2])]:
        for i,P in enumerate(sl):
            for j,Z in enumerate(pts):
                a=W[f][i][j]
                if not a:continue
                dp=sub(P,sl[j]);dx=sub(Z,pts[i])
                for k in range(6):
                    for r in range(6):
                        M[k][r]+=a*(P[k]*dx[r]+P[r]*dx[k]+(dp[k]*dp[r]/C if not f else 0))/2
    require(all(2*s*z[0]+z[3]+z[4]==0 for z in M),'two-query Huber kernel')
    allw=[x for table in W for row in table for x in row]
    return allw,[row[1:] for row in M[1:]]

def verify(data):
    require(data['cap']=='183/100','two-query cap')
    prev=None
    for rec in data['nodes']:
        l=R if rec['lambda']=='golden' else Golden(Q(rec['lambda']))
        v=[Golden(*x) for x in rec['free']]
        w,M=evaluate(l,v)
        require(min(w)>=0,'two-query endpoint multipliers')
        if l==R:
            require(all(R*z[2]-z[3]==0 for z in M),'sign-crossing equality kernel')
            positive([[z[j] for j in (0,1,3,4)] for i,z in enumerate(M) if i!=2])
        else:positive(M)
        if prev is None:require(l==Q(1,8),'two-query left endpoint')
        else:
            require(l>last,'two-query partition')
            lv=lambda t:[(1-t)*x+t*y for x,y in zip(prev,v,strict=True)]
            val=lambda t:evaluate(last+t*(l-last),lv(t))
            wm=val(Q(1,2))[0];require(all(4*z>=a+b for z,a,b in zip(wm,ow,w)),'two-query Bernstein flows')
            z1=val(Q(1,3))[1];z2=val(Q(2,3))[1]
            for A,B,U,V in [(z1,z2,old,M),(z2,z1,M,old)]:
                positive([[18*a-9*b-5*u+2*v0 for a,b,u,v0 in zip(i,j,k,g)] for i,j,k,g in zip(A,B,U,V)])
        prev,last,old,ow=v,l,M,w
    require(last==R,'two-query right endpoint')
    return len(data['nodes'])-1

if __name__=='__main__':
    print('Two-query intervals through the golden ratio',verify(json.loads((Path(__file__).parent/'certificates/constant-two.json').read_text())))
