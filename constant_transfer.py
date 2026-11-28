"""Rational half-line positivity and flow check for the length-two forward transfers."""
from fractions import Fraction as Q
from pathlib import Path
import json
from arithmetic import require
from constant_prefix import gram, positive

def matrix(form,n):
    basis=[[Q(i==j) for i in range(n)] for j in range(n)]
    diag=list(map(form,basis))
    return [[(form([x+y for x,y in zip(u,v)])-diag[i]-diag[j])/2
             for j,v in enumerate(basis)] for i,u in enumerate(basis)]

def coefficients(raw):
    return (Q(raw['a']),Q(raw['beta']),list(map(Q,raw['h'])),
            [list(map(Q,r)) for r in raw['K']])

def tri(K,x,y):
    return K[0][0]*x*x+2*K[0][1]*x*y+K[1][1]*y*y

def forms(l,C,J,raw):
    a,b,h,K=coefficients(raw)
    require(0<=a<=Q(1,3) and 0<b<1/(2*C),'valid transfer and endpoint budget')
    require(K[0][1]==K[1][0],'symmetric storage')
    P0=lambda z:l*(b*J*z[0]**2+J*z[0]*(h[0]*z[1]+h[1]*z[2])+J**2*tri(K,z[1],z[2]))
    positive(matrix(P0,3))
    def form(q,z,terminal):
        p,u,v=z[:3]
        D=1-l/2+(1/l-1)*q
        P=1/C-(1/(2*C)+1/l)*q
        base=p*p/(2*C)-p*u+D*u*u+P*v*v
        base+=b*(p*p+2*p*v+q*v*v)
        base-=(1-q)*p*(h[0]*u+h[1]*v)+(1-q)**2*tri(K,u,v)
        if terminal:
            # Bound m >= J+1 in the unspent multiple of p_n squared.
            return base+(J+1)*(1/(2*C)-b)*(p+q*v)**2
        U,V=z[3:]
        base+=(p+q*v)*(h[0]*U+h[1]*V)+tri(K,U,V)
        return base+a*(1-q)**2*((l-1)*u*u+u*U+u*V-v*U+(v*V-v*v)/C)
    for terminal,n in [(False,5),(True,3)]:
        width=1/Q(J+1)
        mats=[matrix(lambda z:form(q,z,terminal),n) for q in [Q(0),width/2,width]]
        left,mid,right=mats
        centre=[[2*mid[i][j]-(left[i][j]+right[i][j])/2 for j in range(n)] for i in range(n)]
        for M in (left,centre,right):positive(M)

def algebra(l,C):
    # Reconstruct the directed cycle transfer, independently of the storage formula.
    for i in range(7):
        for j in range(i,7):
            d,p,u,v,U,V,w=[Q(int(k==i)+int(k==j)) for k in range(7)]
            ds=[d,d+u,d+u+U];ps=[p,p+v,p+v+V]
            states=[w,w-l*d,w-l*(2*d+u)]
            x=[W-P for W,P in zip(states,ps)];y=[X-D for X,D in zip(x,ds)]
            qs=[D-P for D,P in zip(ds,ps)]
            val=Q(0)
            for sl,pos,sm in [(ps,x,1/(2*C)),(qs,y,0)]:
                for a,b,z in [(0,2,1),(0,1,-2),(1,0,-1),(1,2,-1)]:
                    val+=z*(sl[a]*(pos[b]-pos[a])+sm*(sl[a]-sl[b])**2)
            require(val==(l-1)*u*u+u*U+u*V-v*U+(v*V-v*v)/C,'transfer expansion')

def verify(data):
    l,C=Q(data['lambda']),Q(data['C']);J=data['prefix_updates']
    require((l,C,J)==(1,Q(183,100),11),'unit relaxation theorem settings')
    positive(gram(data,l,C))
    algebra(l,C);forms(l,C,J,data['storage'])
    # For s>=2 the boundary surplus is controlled by this positive polynomial in s-2.
    a=3;b=3-C*C-2*C
    require(4*a+b>0 and 4*a+2*b+1>0 and C<2,'terminal surplus for s >= 2')
    return J,2*J+1

if __name__=='__main__':
    f=Path(__file__).resolve().parent/'certificates/constant-unit-full.json'
    print('Unit relaxation full cap. Prefix and degree-two Bernstein matrix ranks',verify(json.loads(f.read_text())),(5,3))
