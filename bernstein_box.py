"""Exact tensor Bernstein polynomials and rational symmetric-matrix positivity."""
from fractions import Fraction as Q
from itertools import product
from math import comb,lcm

class Poly(dict):
    def __init__(self,v=0):
        super().__init__(v if isinstance(v,dict) else {(0,0,0):Q(v)} if v else {})
    def __add__(self,x):
        if not isinstance(x,Poly):x=Poly(x)
        y=dict(self)
        for k,v in x.items():
            y[k]=y.get(k,0)+v
            if not y[k]:del y[k]
        return Poly(y)
    __radd__=__add__
    def __neg__(self):return Poly({k:-v for k,v in self.items()})
    def __sub__(self,x):return self+(-x)
    def __rsub__(self,x):return (-self)+x
    def __mul__(self,x):
        if not isinstance(x,Poly):return Poly({k:v*x for k,v in self.items()}) if x else Poly()
        y={}
        for (i,j,k),v in self.items():
            for (p,q,r),a in x.items():
                key=(i+p,j+q,k+r);y[key]=y.get(key,0)+v*a
        return Poly({k:v for k,v in y.items() if v})
    __rmul__=__mul__
    def __truediv__(self,x):return self*Q(1,x)
    def __pow__(self,n):
        if n==0:return Poly(1)
        if n==1:return self
        half=self**(n//2)
        return half*half*(self if n%2 else 1)

def variables():
    return tuple(Poly({tuple(int(i==j) for i in range(3)):Q(1)}) for j in range(3))

def bernstein(entries):
    deg=tuple(max((k[a] for e in entries for k in e),default=0) for a in range(3))
    shape=tuple(v+1 for v in deg)
    inds=list(product(*(range(d) for d in shape)))
    width=len(entries)
    arr={k:[e.get(k,0) for e in entries] for k in inds}
    for dim,order in enumerate(deg):
        dst={}
        for k in inds:
            block=[Q(0)]*width;i=k[dim]
            for j in range(i+1):
                h=list(k);h[dim]=j
                coeff=Q(comb(i,j),comb(order,j))
                for idx,z in enumerate(arr[tuple(h)]):
                    if z:block[idx]+=coeff*z
            dst[k]=block
        arr=dst
    den=lcm(*(x.denominator for v in arr.values() for x in v))
    return shape,{k:tuple(x.numerator*(den//x.denominator) for x in v) for k,v in arr.items()}

def psd(v,n):
    A=[[0]*n for _ in range(n)];k=0
    for i in range(n):
        for j in range(i,n):A[i][j]=A[j][i]=v[k];k+=1
    prev=1
    for r in range(n):
        pivot=A[r][r]
        if pivot<0:return False
        if pivot==0:
            if any(A[r][r:]):return False
            continue
        for i in range(r+1,n):
            h=A[r][i]
            for j in range(i,n):
                A[i][j]=(pivot*A[i][j]-h*A[r][j])//prev
        prev=pivot
    return True

def halve(shape,arr,axis):
    n=shape[axis]-1;left={};right={};sub=[range(x) for x in shape];sub[axis]=[0]
    for idx in product(*sub):
        key=list(idx);v=[]
        for j in range(n+1):
            key[axis]=j;v.append(arr[tuple(key)])
        for d in range(n+1):
            key[axis]=d;left[tuple(key)]=tuple(x<<(n-d) for x in v[0])
            key[axis]=n-d;right[tuple(key)]=tuple(x<<(n-d) for x in v[-1])
            v=[tuple(x+y for x,y in zip(a,b)) for a,b in zip(v,v[1:])]
    return left,right

def certify(entries,n,route=(2,0,2,1),maxdepth=24):
    shape,arr=bernstein(entries)
    corners=list(product(*([0,k-1] if k>1 else [0] for k in shape)))
    axes=[i for i in route if shape[i]>1]
    def walk(B,depth,history):
        if all(psd(v,n) for v in B.values()):return 1
        if not axes or depth==maxdepth or any(not psd(B[k],n) for k in corners):
            raise ValueError(f'failed Bernstein box, shape {shape}, splits {history}')
        ax=axes[depth%len(axes)]
        L,R=halve(shape,B,ax)
        return walk(L,depth+1,history+[(ax,0)])+walk(R,depth+1,history+[(ax,1)])
    return shape,walk(arr,0,[])
