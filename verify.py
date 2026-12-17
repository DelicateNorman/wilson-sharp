"""Rigorous enclosure of the Wilson-window infimum. See proof.md.
No eigensolver or floating-point input is used here. Requires python-flint."""
from flint import arb, acb, arb_mat, ctx
import json, sys
from pathlib import Path
from functools import lru_cache
from math import factorial

ctx.prec=384
P=arb.pi()
N=60
LOW=arb("1.0203726701")
HIGH=arb("1.0203726703")
V0=arb("1.2")

def require(test,msg):
    if not test: raise ValueError(msg)

def read(path):
    data=json.loads(Path(path).read_text())
    require(type(data) is list and 2<=len(data)<=200,'bad mesh length')
    old=-1
    for row in data:
        require(type(row) is list and len(row)==2,'endpoint format')
        p,c=row
        require(type(p) is int and old<p<=600000,'unordered mesh')
        require(type(c) is list and len(c)==N and all(type(x) is int and abs(x)<=10**16 for x in c) and c[0]!=0,'bad vector')
        old=p
    require(data[0][0]==0 and old==600000,'missing endpoints')
    return data

sqrt=[arb(n).sqrt() for n in range(2*N+3)]
def elem(j,k,size):
    # Row m and column n in the normalized Hermite basis, real part on even indices.
    a=(2*P).sqrt()*acb(j,k)
    row=[acb((-P*(j*j+k*k)).exp())]
    for n in range(1,2*size-1):
        row.append(-a.conjugate()*row[-1]/sqrt[n])
    out=[v.real for v in row[::2]]
    for m in range(1,2*size-1):
        row=[(a*row[n]+(sqrt[n]*row[n-1] if n else 0))/sqrt[m] for n in range(len(row))]
        if m%2==0:out.extend(v.real for v in row[::2])
    return arb_mat(size,size,out)

def table(s):
    # Orbit averages over independent changes of signs.
    return [(1,0,arb('0.4689576')-arb('0.85')*s),(0,1,arb('0.4689576')+arb('0.85')*s),
            (1,1,arb('0.11042868')),(2,0,arb('-0.0118604')),(0,2,arb('-0.0118604')),
            (2,1,arb('-0.00232644')),(1,2,arb('-0.00232644')),(2,2,arb('-0.00011003')),
            (3,0,arb('0.00020371')),(0,3,arb('0.00020371')),
            (3,1,arb('0.00005348')),(1,3,arb('0.00005348'))]

def coeffs(s):
    result={}
    for j,k,w in table(s):
        for u in (j,-j):
            for v in (k,-k):result[u,v]=result.get((u,v),0)+w/4
    require(sum(abs(u) for u in result.values())<V0,'potential norm')
    return result

def product(a,b):
    c={}
    for (j,k),x in a.items():
        for (l,m),y in b.items():
            key=(abs(j+l),abs(k+m))
            c[key]=c.get(key,0)+x*y
    return c

@lru_cache(None)
def mat(j,k):
    return elem(j,k,N+1)

def linear(c):
    return sum((v*mat(*key) for key,v in c.items()),arb_mat(N+1,N+1))

def matrices():
    # Interpolate the bounded perturbation and its square from two endpoint kernels.
    a,b=coeffs(arb(0)),coeffs(arb(3)/5)
    slope={k:5*(b[k]-a[k])/3 for k in a}
    return (linear(a),linear(slope),linear(product(a,a)),linear(product(a,slope))*2,
            linear(product(slope,slope)))

def dot(a,b):
    return (a.transpose()*b)[0,0]

def endpoint(row,mats):
    p,c=row
    s=arb(p)/10**6
    u=arb_mat(N+1,1,c+[0])
    u=u*(1/dot(u,u).sqrt())
    t=arb_mat(N+1,1)
    for i in range(N):
        t[i,0]+=(4*i+1)*u[i,0]
        off=s*sqrt[2*i+1]*sqrt[2*i+2]
        t[i+1,0]+=off*u[i,0]
        t[i,0]+=off*u[i+1,0]
    a,b,d,h,f=mats
    v=(a+s*b)*u
    v2=(d+s*h+(s*s)*f)*u
    mu=dot(u,t+v)
    var=dot(t,t)+2*dot(t,v)+dot(u,v2)-mu*mu
    second=5*(1-s*s).sqrt()-V0
    require(mu<second and var.upper()>=0,'invalid Temple data')
    return s,mu,var,mu-var/(second-mu),u

def lower(data,mats,verbose=False):
    previous=None
    for row in data:
        s,mu,var,lb,u=endpoint(row,mats)
        if previous is None:
            first=(mu,var,u)
            require(lb>LOW,'central lower bound')
            print('central mean',mu.str(19),'variance',var.str(8),'lower',lb.str(19))
        else:
            a,y=previous
            r=(a+s)/2
            for edge,value in [(a,y),(s,lb)]:
                tangent=LOW*(1-r*edge)/(1-r*r).sqrt()
                require(value>tangent,'insufficient lower certificate at '+str(row[0]))
        if verbose:print('mesh',row[0],lb.str(18))
        previous=(s,lb)
    require(1+(-P).exp()>LOW,'outer scales')
    print('lower PASS:',len(data),'nodes and both outer rays')
    return first

def upper(first):
    mu,var,u=first
    tail=arb('1e-45')
    t=2*P*13**2
    shell=8*13*26*N*t**118/factorial(118)*(-t/2+arb(118**2)/t).exp()
    require(2*shell<tail,'lattice tail')
    eta=tau=tail
    for j in range(13):
        for k in range(j+1):
            if not j: continue
            # Compression uses a real vector: <u,D(j,k)u> is real and sign symmetric.
            # Include the swapped pair separately even for asymmetric input.
            for a,b in ([(j,k),(k,j)] if j!=k else [(j,k)]):
                h=abs(dot(u,mat(a,b)*u))*(4 if a*b else 2)
                eta+=h
                tau+=h*(a+b)
    require(eta<arb('0.5'),'Zak norm not separated')
    d=(1-eta).rsqrt()-1
    weighted=tau/(2*(1-eta)*(1-eta).sqrt())
    hv=sum((4*i+1)*u[i,0]*u[i,0] for i in range(N))
    E=d*hv.sqrt()+2*P.sqrt()*weighted
    r=var.upper().sqrt()
    U=mu+2*r*d+E*E+V0*d*d
    print('lattice defects',eta.str(9),tau.str(9),'distance',d.str(9),'energy norm',E.str(9))
    print('corrected upper',U.str(19))
    require(mu>0 and U<HIGH,'insufficient upper certificate')
    print('upper PASS')

if __name__=='__main__':
    data=read(sys.argv[1] if len(sys.argv)>1 else 'witness.json')
    upper(lower(data,matrices()))
    print('PASS: 1.0203726701 < inf J < 1.0203726703')
