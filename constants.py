"""Finite checks in addition to the original #2133 certificate. Requires python-flint."""
from math import factorial
from flint import arb, arb_mat, ctx
import verify as old
from verify import N, P, sqrt, dot, require, mat

def central(data, mats):
    _, mu, var, low, u = old.endpoint(data[0], mats)
    require(all(a==0 for a in data[0][1][1::2]),'central Fourier symmetry')
    require(u[0,0]>arb('.998'),'central direction')
    require(arb('1.0203726701839')<mu<arb('1.0203726701840'),'central energy')
    require(var>=0 and var<arb('1e-12'),'full residual')
    require(low>arb('1.0203726701835'),'central lower')
    t = 2*P*13**2
    tail = arb('1e-40')
    shell = 8*13*26**2*N*t**118/factorial(118)*(-t/2+arb(118**2)/t).exp()
    require(2*shell<tail and (arb(239)/13-27*P).exp()<arb('0.5'),'weighted tail')
    eta = tau = tau2 = tail
    for j in range(13):
        for k in range(13):
            if j+k==0:continue
            h=abs(dot(u,mat(j,k)*u))*(4 if j*k else 2)
            eta+=h
            tau+=h*(j+k)
            tau2+=h*(j*j+k*k)
    require(eta<arb('1.8e-7') and tau<arb('8.15e-7') and tau2<arb('2e-5'),'density defects')
    d = (1-eta).rsqrt()-1
    b = tau*(1-eta).rsqrt()/2/(1-eta)
    hv = sum((4*i+1)*u[i,0]**2 for i in range(N))
    require(hv<arb('1.03'),'oscillator norm')
    E = d*hv.sqrt()+2*P.sqrt()*b
    loss = 2*var.sqrt()*d+E**2+arb('1.2')*d**2
    require(loss<arb('3e-12') and mu+loss<arb('1.0203726701865'),'corrected energy')
    print('central lower',low.str(20),'upper',(mu+loss).str(20))
    print('energy excess',loss.str(10),'density sums',*[a.str(8) for a in (eta,tau,tau2)])
    return mu,u

def scale(mu,u,mats,entries=(-2143,825,320,83)):
    v=arb_mat(N+1,1)
    for i,x in enumerate(entries):
        v[2*i+1,0]=arb(x)/10000
    a,b,aa,ab2,bb=mats
    hv=arb_mat(N+1,1)
    lu=arb_mat(N+1,1)
    for i in range(N):
        hv[i,0]=(4*i+1)*v[i,0]
        c=sqrt[2*i+1]*sqrt[2*i+2]
        lu[i+1,0]+=c*u[i,0]
        lu[i,0]+=c*u[i+1,0]
    p=hv-mu*v+lu
    r2=dot(p,p)+2*dot(p,a*v+b*u)+dot(v,aa*v)+dot(v,ab2*u)+dot(u,bb*u)
    q=dot(v,hv-mu*v+a*v+2*(lu+b*u))
    print('scale vHv',dot(v,hv).str(9),'quadratic',q.str(10),'residual^2',r2.str(10))
    require(dot(v,hv)<arb('0.4') and dot(v,v)<arb('0.06'),'scale vector size')
    require(q>arb('-0.32') and 0<=r2<arb('.01'),'scale response')


def outer(data,mats):
    start=next(i for i,e in enumerate(data) if e[0]==8092)
    target=arb('1.020373')
    bounds=[old.endpoint(row,mats) for row in data[start:]]
    margins=[]
    for left,right in zip(bounds,bounds[1:]):
        m=(left[0]+right[0])/2
        for s,_,_,lb,_ in (left,right):
            margins.append(lb-target*(1-m*s)/(1-m*m).sqrt())
    require(margins and all(x>0 for x in margins),'outer tangent')
    require(1+(-P).exp()>target,'large scale')
    print('outer |s| >= .008092 above 1.020373;',len(bounds),'nodes, least margin',min(margins).str(10))

def run():
    data=old.read('witness.json')
    mats=old.matrices()
    mu,u=central(data,mats)
    scale(mu,u,mats)
    outer(data,mats)

if __name__=='__main__':
    run()

