"""Exact all-horizon tail certificate for an interval of relaxation parameters."""
from fractions import Fraction as Q
from pathlib import Path
import json
from arithmetic import require
from constant_prefix import positive
from constant_transfer import algebra, matrix, coefficients, tri
from range_prefix import gram

def check_mid(left,mid,right):
    n=len(left)
    centre=[[2*mid[i][j]-(left[i][j]+right[i][j])/2 for j in range(n)] for i in range(n)]
    return positive(centre)

def check_prefix(nodes,J,C,lo,hi):
    prev=None
    for node in nodes:
        l=Q(node['lambda'])
        require(Q(node['C'])==C and node['prefix_updates']==J,'uniform prefix parameters')
        right=gram(node,l,C)
        positive(right)
        if prev is None:
            require(l==lo,'left prefix endpoint')
        else:
            require(v<l,'increasing interval partition')
            mid={'prefix_updates':J,'internal_weights':[
                [(Q(x)+Q(y))/2 for x,y in zip(a,b,strict=True)]
                for a,b in zip(prev['internal_weights'],node['internal_weights'],strict=True)]}
            check_mid(left,gram(mid,(v+l)/2,C),right)
        prev,v,left=node,l,right
    require(prev is not None and v==hi,'right prefix endpoint')

def quadratic(S,z):
    return sum(v*w*S[i][j] for i,v in enumerate(z) for j,w in enumerate(z))

def tail(data,C,lo,hi,J,I):
    S=[[[Q(x) for x in row] for row in H] for H in data['transient_storage']]
    A=list(map(Q,data['transient_transfer']))
    a,b,h,K=coefficients(data['stationary'])
    require(len(A)==len(S)==I-J-1 and all(0<=v<=Q(1,3) for v in [a,*A]),'transfer budgets')
    require(all(len(B)==3 and all(len(row)==3 for row in B) and B==list(map(list,zip(*B))) for B in S),'transient storage dimensions and symmetry')
    require(0<b<1/(2*C) and K[0][1]==K[1][0],'stationary budget and symmetry')
    positive(S[0])
    def base(q,p,u,v):
        return p*p/(2*C)-p*u+(1-hi/2+(1/hi-1)*q)*u*u+(1/C-(1/(2*C)+1/lo)*q)*v*v
    def transfer(q,z,weight):
        p,u,v,U,V=z
        return weight*(1-q)**2*((hi-1)*u*u+u*U+u*V-v*U+(v*V-v*v)/C)
    for k,B in enumerate(S):
        i=J+1+k;q=Q(1,i)
        def local(z):
            p,u,v=z[:3];pn=p+q*v
            ans=base(q,p,u,v)-quadratic(B,[p,u,v])
            if len(z)==3:return ans+i*pn*pn/(2*C)
            U,V=z[3:]
            if i+1==I:nxt=b*i*pn*pn+pn*(h[0]*U+h[1]*V)+tri(K,U,V)
            else:nxt=quadratic(S[k+1],[pn,(1+q)*U,(1+q)*V])
            return ans+transfer(q,z,A[k])+nxt
        for n in (3,5):positive(matrix(local,n))
    def stationary(q,z):
        p,u,v=z[:3];pn=p+q*v
        out=base(q,p,u,v)+b*(p*p+2*p*v+q*v*v)
        out-=(1-q)*p*(h[0]*u+h[1]*v)+(1-q)**2*tri(K,u,v)
        if len(z)==3:return out+I*(1/(2*C)-b)*pn*pn
        U,V=z[3:]
        return out+pn*(h[0]*U+h[1]*V)+tri(K,U,V)+transfer(q,z,a)
    for n in (3,5):
        left,mid,right=[matrix(lambda z:stationary(q,z),n) for q in (Q(0),Q(1,2*I),Q(1,I))]
        positive(left);check_mid(left,mid,right);positive(right)
    return 2*len(S),6

def verify(data):
    C,lo,hi=map(Q,[data['C'],data['lo'],data['hi']]);J=data['prefix_updates'];I=data['stationary_start']
    require((C,J,I)==(Q(183,100),22,128) and (lo,hi) in ((Q(1,8),Q(1,4)),(Q(1,4),Q(81,50))),'relaxation rectangle')
    check_prefix(data['prefix_nodes'],J,C,lo,hi)
    require(1+J*lo>=2 and 0<lo<hi<2 and C<2,'endpoint reserve')
    z=3-C*C-2*C
    require(12+z>0 and 13+2*z>0,'terminal determinant on s>=2')
    algebra(lo,C);algebra(hi,C)
    return len(data['prefix_nodes'])-1,*tail(data,C,lo,hi,J,I)

if __name__=='__main__':
    d=Path(__file__).resolve().parent/'certificates/constant-range.json'
    print('Relaxation intervals, transition matrices, half-line Bernstein matrices',verify(json.loads(d.read_text())))
