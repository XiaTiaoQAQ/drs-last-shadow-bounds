"""Independent edge expansion and interval coverage for all of Conjecture 5.1."""
from fractions import Fraction as Q
from pathlib import Path
import json
from arithmetic import require
from constant_range import verify as tail
from constant_finite_range import verify as short
from constant_two import verify as two
from constant_physical import verify_slice

def row_tables(n,l,theta,kind):
    s=1+(n-1)*l;H=2*s
    tables=[]
    for k in (0,1):
        end=n if k else n+1
        w=[[Q(0)]*(end+1) for _ in range(end+1)]
        for i in range(1,n):
            if kind=='short':
                a=Q(1,n-i);w[i][n]+=a;w[n][i]+=a
            else:
                r=i*((i-1)*l+theta)
                w[i][i+1]+=r/H;w[i+1][i]+=(r+i*l)/H;w[i][0]+=l/H
                delta=l*(1-theta)/(2*s-(i-1)*l-1) if k else theta*l/s
                if k:w[i][0]+=delta/H;w[n][i]+=delta/H;w[n][0]-=delta/H
                else:w[i][0]-=delta/H;w[i][end]+=delta/H;w[end][0]+=delta/H
        if not k and kind!='short':
            eta=(n-1)*theta*l/H;w[n][end]+=eta;w[end][n]+=eta
        w[n][0]+=1 if kind=='short' else (s+1)/H
        if not k:w[0][n]+=1/(s+1);w[end][0]+=1/(s+1);w[end][n]+=s/(s+1)
        require(min(v for row in w for v in row)>=0,'nonnegative analytic arrows')
        require(all(sum(w[i])-sum(row[i] for row in w)==(i==end)-(i==0) for i in range(end+1)),'analytic flow')
        tables.append(w)
    return tables

def edge_value(w,p,d,t,l,c,tabs):
    n=len(p);s=1+(n-1)*l;x=[];y=[]
    value=w*w/(4*s)
    for P,D in zip(p,d):
        x.append(w-P);y.append(w-P-D);w-=l*D
    for k,sl,z,tab in [(0,[0,*p,t],[0,*x,y[-1]],tabs[0]),(1,[0,*[D-P for D,P in zip(d,p)]],[0,*y],tabs[1])]:
        for i,row in enumerate(tab):
            for j,a in enumerate(row):
                if a:value+=a*(sl[i]*(z[j]-z[i])+((sl[i]-sl[j])**2/(2*c) if not k else 0))
    return value

def physical(p,d,g,l,c,th):
    n=len(p);s=1+(n-1)*l;q=1/s;b=q*l;r=2/(1+q)
    A=b*sum(d[:-1]);D,P=d[-1],p[-1];e=0;v=0
    for k in range(n-1):
        tau=k*b;T=tau+b
        u=(d[k+1]-d[k])/b;w=(p[k+1]-p[k])/b
        B=p[k]**2/(2*c)+(1-th)*d[k]**2/2+T*(d[k]*w-p[k]*u)
        B+=T*(tau*(1-l/2)+q*(th+l*(1-th-l)/2))*u*u+T*(tau+q*(th+l/2))*w*w/c
        B+=(1-th)*(d[k]-p[k]-D+P)*(q*(d[k]+p[k])+e)/(2-tau-q)
        B+=th*(p[k]-g)*(-A-q*(P+D+g/c))
        v+=b*B;e+=b*d[k]
    v+=(A+(1+q)*D+q*r*g)**2/(2*q)
    v+=((3+q)*P*P+2*r*(c*q-1)*P*g+(2-c*q*r*r)*g*g)/(2*c)-(1-th)*(1-q)*D*D/2
    v+=th*(1-q)*((g-P)*D+(P-g)**2/c)
    return v/2   # HS/s = 2S

def terminal(p,d,t,l,c):
    n=len(p);s=1+(n-1)*l;D,P=d[-1],p[-1]
    dd=[x-D for x in d[:-1]];v=0
    for i,x in enumerate(dd):
        j=n-1-i
        v+=(x*x+(p[i]-P)**2/c-l*x*sum(dd[i:]))/j
    return v+s*D*D+2*s*D*t/(s+1)+(2*P*P+2*(c-s)*P*t/(s+1)+t*t)/(2*c)+l*t*sum(dd)/(s+1)

def identities():
    c=Q(183,100)
    for n,l,th in [(2,Q(1,11),Q(2,5)),(5,Q(3,40),Q(3,10))]:
        m=2*n+1;s=1+(n-1)*l
        for typ in ('short','physical'):
            w=row_tables(n,l,th,typ)
            for i in range(m):
                for j in range(i,m):
                    z=[Q(int(k==i)+int(k==j)) for k in range(m)]
                    p,d,t=z[:n],z[n:2*n],z[-1]
                    a=edge_value(Q(0),p,d,t,l,c,w)
                    b=terminal(p,d,t,l,c) if typ=='short' else physical(p,d,t,l,c,th)
                    require(a==b,'polarized analytic decomposition')
                    require(edge_value(2*s,p,[u+1 for u in d],t,l,c,w)==a,'equality direction')
    # At c*=2 sqrt(2)-1 the constant term in the budget vanishes.
    require((c+1)**2>8 and c<2,'rational outer cap')
    f=lambda h:(2-2*h)*(h+6-2*c)-2*c*h
    require(f(0)>0 and f(Q(3,5))==Q(39,250),'short-time concave polynomial endpoints')
    require(Q(50,33)-1<=Q(3,5),'physical and short-time overlap')

def verify(root):
    def read(name):return json.loads((root/name).read_text())
    identities()
    d=read('constant-physical.json');lo=Q(0);results=[]
    require(Q(d['lambda_cap'])==Q(1,8),'underrelaxation interval')
    for v in d['slices']:
        require(Q(v['qa'])==lo and Q(v['cap'])==Q(1,8),'physical partition')
        results.append(verify_slice(v));lo=Q(v['qb'])
    require(lo==Q(33,50),'final physical interval')
    trans=[]
    for name,lo,hi in [('constant-range-eighth.json',Q(1,8),Q(1,4)),('constant-range.json',Q(1,4),Q(81,50))]:
        u=read(name);require((Q(u['lo']),Q(u['hi']))==(lo,hi),'large horizon cover')
        trans.append(tail(u))
    require(Q(81,50)**2-Q(81,50)-1>0,'outer relaxation endpoint')
    return results,trans,short(read('constant-short-range.json')),two(read('constant-two.json'))

if __name__=='__main__':
    print('Complete constant-relaxation certificate',verify(Path(__file__).resolve().parent/'certificates'),flush=True)
