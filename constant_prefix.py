"""Exact local Gram certificate for the initial part of the constant-relaxation proof."""
from fractions import Fraction as Q
from pathlib import Path
import json
from arithmetic import require

def positive(matrix):
    a=[r.copy() for r in matrix]
    for k,row in enumerate(a):
        pivot=row[k]
        require(pivot>0,"positive prefix Schur pivot")
        for i in range(k+1,len(a)):
            z=a[i][k]/pivot
            for j in range(i,len(a)):
                a[i][j]-=z*row[j]
                a[j][i]=a[i][j]
    return len(a)

def gram(data,l,C):
    J=data['prefix_updates'];m=2*J+1
    e=[(i,j) for i in range(J+1) for j in range(J+1) if i!=j]
    corrections=[]
    for table,raw in enumerate(data['internal_weights']):
        final=list(map(Q,raw))
        require(len(final)==len(e) and min(final)>=0,'nonnegative local arrows')
        old=[(min(i,j)+1)*(min(i,j)*l+table+(l if i>j else 0)) if abs(i-j)==1 else Q(0) for i,j in e]
        h=[v-u for v,u in zip(final,old)]
        for k in range(J+1):
            require(sum(v*((i==k)-(j==k)) for v,(i,j) in zip(h,e))==0,'local circulation')
            require(sum(v*(j-i) for v,(i,j) in zip(h,e) if i==k)==0,'local first moment')
        corrections.append(h)
    require(len(corrections)==2,'two oracle tables')
    def form(vector):
        p=vector[:J+1];du=vector[J+1:]
        d=[Q(0)];w=[Q(0)]
        for u in du:
            w.append(w[-1]-l*d[-1]);d.append(d[-1]+u)
        x=[a-b for a,b in zip(w,p)];y=[a-b for a,b in zip(x,d)]
        q=[a-b for a,b in zip(d,p)]
        val=0
        for k,u in enumerate(du,1):
            v=p[k]-p[k-1]
            val+=l*p[k-1]**2/(2*C)-k*l*p[k-1]*u
            val+=k*((k-1)*l*(1-l/2)+1-l*l/2)*u*u
            val+=k*((k-1)*l/C+l/(2*C)-1)*v*v
        for weights,slope,pos,coef in zip(corrections,(p,q),(x,y),(1/(2*C),0)):
            val+=sum(z*(slope[i]*(pos[j]-pos[i])+coef*(slope[i]-slope[j])**2)
                     for z,(i,j) in zip(weights,e))
        return val
    rows=[[Q(i==j) for i in range(m)] for j in range(m)]
    diag=list(map(form,rows))
    return [[(form([u+v for u,v in zip(a,b)])-diag[i]-diag[j])/2
             for j,b in enumerate(rows)] for i,a in enumerate(rows)]

def verify(data):
    l=Q(data['lambda']);C=Q(data['C']);J=data['prefix_updates']
    require((l,C,J)==(1,1,4),'prefix theorem parameters')
    return positive(gram(data,l,C))

if __name__=='__main__':
    p=Path(__file__).resolve().parent/'certificates/constant-prefix.json'
    print('Prefix Gram positive pivots',verify(json.loads(p.read_text())))
