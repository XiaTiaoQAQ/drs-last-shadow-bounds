"""Sparse exact assembly of the repaired adjacent-edge prefix."""
from fractions import Fraction as Q
from math import lcm
from arithmetic import require

def add(x, y, scale=1):
    out=x.copy()
    for k,a in y.items():
        out[k]=out.get(k,0)+scale*a
        if out[k]==0:del out[k]
    return out

def gram(data,l,C):
    J=data['prefix_updates'];m=2*J+1
    require(len(data['internal_weights'])==2,'two prefix tables')
    e=[(i,j) for i in range(J+1) for j in range(J+1) if i!=j]
    a,b=l.numerator,l.denominator
    p=[{j:1} for j in range(J+1)]
    u=[{J+1+j:1} for j in range(J)]
    d=[{}];w=[{}]   # w stores b times the actual state.
    terms=[]
    def term(k,x,y):
        if k and x and y:terms.append((Q(k),x,y))
    for h,du in enumerate(u,1):
        w.append(add(w[-1],d[-1],-a));d.append(add(d[-1],du))
        dv=add(p[h],p[h-1],-1)
        term(l/(2*C),p[h-1],p[h-1]);term(-h*l,p[h-1],du)
        term(h*((h-1)*l*(1-l/2)+1-l*l/2),du,du)
        term(h*((h-1)*l/C+l/(2*C)-1),dv,dv)
    x=[add(W,P,-b) for W,P in zip(w,p)]
    y=[add(X,D,-b) for X,D in zip(x,d)]
    for t,(weights,sl,z) in enumerate(zip(data['internal_weights'],(p,[add(D,P,-1) for D,P in zip(d,p)]),(x,y))):
        require(len(weights)==len(e),'prefix edge count')
        bal=[Q(0)]*(J+1);mom=bal.copy()
        for raw,(i,j) in zip(weights,e):
            weight=Q(raw)
            require(weight>=0,'nonnegative prefix multiplier')
            base=(min(i,j)+1)*(min(i,j)*l+t+(l if i>j else 0)) if abs(i-j)==1 else 0
            h=weight-base
            if not h:continue
            bal[i]+=h;bal[j]-=h;mom[i]+=(j-i)*h
            term(h/b,sl[i],add(z[j],z[i],-1))
            if t==0:
                dp=add(p[i],p[j],-1)
                term(h/(2*C),dp,dp)
        require(not any(bal) and not any(mom),'circulation and first moments')
    den=lcm(*(q.denominator for q,x,y in terms))
    A=[[0]*m for _ in range(m)]
    for q,x,y in terms:
        k=q.numerator*(den//q.denominator)
        for i,s in x.items():
            for j,t in y.items():
                A[i][j]+=k*s*t;A[j][i]+=k*s*t
    return [[Q(v,2*den) for v in row] for row in A]
