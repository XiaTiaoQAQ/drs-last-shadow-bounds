"""Exact polynomial full-interpolation certificates on short constant-relaxation horizons."""
from fractions import Fraction as Q
from math import lcm
from arithmetic import require
from range_prefix import add
from constant_prefix import positive
from pathlib import Path
import json

def weights(n,l,t,data):
    s=1+(n-1)*l
    Z=[0]+[2*s-i*l-t for i in range(n-t)]+[s]
    h=len(Z)-1
    W=[[Q(0)]*(h+1) for _ in range(h+1)]
    for i in range(1,n):
        R=i*((i-1)*l+t)
        W[i][i+1]+=R*(s+1);W[i+1][i]+=(R+i*l)*(s+1);W[i][0]+=l*(s+1)
    W[n][0]+=(s+1)**2
    if not t:
        W[0][n]+=2*s;W[h][0]+=2*s;W[h][n]+=2*s*s
    raw,origin=data
    require(len(raw)==h-1 and all(len(row)==h for row in raw) and len(origin)==(0 if t else h),'free edge table dimensions')
    for i,row in enumerate(raw,1):
        for j,a in enumerate(row,1):
            if i==j:require(a==0,'self edge parameter');continue
            if not a:continue
            w=Z[i]*a;u=a*(Z[j]-Z[i])
            W[i][j]+=w;W[i][0]+=u;W[h][i]+=w+u
            W[h][0]-=u
            if j<h:W[h][j]-=w
    for i,a in enumerate(origin,1):
        if i==n:require(a==0,'reference origin edge');continue
        u=a*Z[n];v=-a*Z[i]
        W[0][i]+=u;W[0][n]+=v
        if i!=h:W[h][i]-=u
        W[h][n]-=v;W[h][0]+=u+v
    require(all(W[i][i]==0 for i in range(h+1)),'diagonal zero')
    require(all(sum(W[i])-sum(row[i] for row in W)==(2*s*(s+1))*((i==h)-(i==0)) for i in range(h+1)),'exact objective flow')
    return W

def evaluate(n,l,C,F,gram=True):
    s=1+(n-1)*l;m=2*n+2;a,b=l.numerator,l.denominator
    p=[{1+i:1} for i in range(n)];d=[{1+n+i:1} for i in range(n)]
    t={m-1:1};w={0:b};xs=[];ys=[]
    for P,D in zip(p,d):
        X=add(w,P,-b);Y=add(X,D,-b);xs.append(X);ys.append(Y);w=add(w,D,-a)
    allw=[];terms=[((s+1)/2,{0:1},{0:1})]
    for k,sl,z in [(0,[{},*p,t],[{},*xs,ys[-1]]),(1,[{},*[add(D,P,-1) for D,P in zip(d,p)]],[{},*ys])]:
        ws=weights(n,l,k,F[k]);allw.extend(u for row in ws for u in row)
        if not gram:continue
        for i,row in enumerate(ws):
            for j,h in enumerate(row):
                if not h:continue
                terms.append((h/b,sl[i],add(z[j],z[i],-1)))
                if k==0:
                    dif=add(sl[i],sl[j],-1);terms.append((h/(2*C),dif,dif))
    if not gram:return allw,None
    form=[[0]*m for _ in range(m)];den=lcm(*(u.denominator for u,x,y in terms))
    for u,x,y in terms:
        c=u.numerator*(den//u.denominator)
        for i,v in x.items():
            for j,z in y.items():
                form[i][j]+=c*v*z;form[j][i]+=c*v*z
    require(all(2*s*row[0]+sum(row[1+n:1+2*n])==0 for row in form),'affine equality trajectory')
    return allw,[[Q(z,2*den) for z in row[1:]] for row in form[1:]]

def combine(A,B,t):
    return [([[(1-t)*x+t*y for x,y in zip(row,col,strict=True)] for row,col in zip(a,b,strict=True)],
             [(1-t)*x+t*y for x,y in zip(u,v,strict=True)]) for (a,u),(b,v) in zip(A,B,strict=True)]

def short(n,nodes,C,den,lo,hi):
    A=None;count=0
    for rec in nodes:
        b=Q(rec['lambda']);B=[([[Q(x,den) for x in row] for row in g], [Q(x,den) for x in o]) for g,o in rec['free']]
        w3,R=evaluate(n,b,C,B);require(min(w3)>=0,'nonnegative endpoint weights');positive(R)
        if A is None:require(b==lo,'short left endpoint')
        else:
            require(a<b,'increasing short knots')
            R1=evaluate(n,(2*a+b)/3,C,combine(A,B,Q(1,3)))[1]
            R2=evaluate(n,(a+2*b)/3,C,combine(A,B,Q(2,3)))[1]
            wm=evaluate(n,(a+b)/2,C,combine(A,B,Q(1,2)),False)[0]
            require(all(4*m>=x+y for m,x,y in zip(wm,w0,w3)),'nonnegative middle Bernstein weights')
            for L,U,V,E in [(R0,R1,R2,R),(R,R2,R1,R0)]:
                # Six times the inner degree-three Bernstein coefficient matrix.
                M=[[18*u-9*v-5*w+2*z for u,v,w,z in zip(r,s,t,h)] for r,s,t,h in zip(U,V,L,E)]
                positive(M)
            count+=1
        a,A,R0,w0=b,B,R,w3
    require(A is not None and a==hi,'short right endpoint')
    return count

def verify(data):
    C=Q(data['C']);lo,hi=map(Q,data['domain']);den=data['denominator']
    require((C,lo,hi,den)==(Q(183,100),Q(1,8),Q(81,50),10**11),'short interval settings')
    require(set(data['horizons'])==set(map(str,range(3,23))),'every horizon from 3 to 22')
    return sum(short(int(n),nodes,C,den,lo,hi) for n,nodes in data['horizons'].items())

if __name__=='__main__':
    p=Path(__file__).resolve().parent/'certificates/constant-short-range.json'
    print('Short-horizon relaxation intervals',verify(json.loads(p.read_text())))
