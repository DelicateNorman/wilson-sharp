"""Second check for the refined example by translating a Bargmann polynomial.
Independent of direct.py and verify.py. Uses only the coefficients in candidate.json.
"""
from flint import arb, acb, acb_poly,ctx
from math import factorial
from pathlib import Path
from functools import lru_cache
import json

def run(data):
    ctx.prec=1024
    c=data['c']
    assert len(c)==135 and all(not x for x in c[1::2])
    n=268
    w=arb(sum(x*x for x in c)).rsqrt()
    a=[w*value for value in c]
    fac=[factorial(i) for i in range(n+1)]
    b=acb_poly([a[i//2]/arb(fac[i]).sqrt() if i%2==0 else 0 for i in range(n+1)])
    h=acb_poly([b[i]*(2*i+1) for i in range(n+1)])
    pi=arb.pi()
    @lru_cache(None)
    def overlap(j,k,weighted=False):
        z=(2*pi).sqrt()*acb(j,k)
        shift=acb_poly([z,1])
        u=b(shift)
        v=h(shift) if weighted else u
        s=sum((-1)**i*fac[i]*(u[i]*v[i].conjugate()).real for i in range(n+1))
        return (-pi*(j*j+k*k)).exp()*s
    def corr(j,k,weighted=False):
        # Fourier symmetry and separate sign symmetry of the real part
        return overlap(max(abs(j),abs(k)),min(abs(j),abs(k)),weighted)
    P={}
    for j,k,r in data['V']:
        assert j>=k>=0 and j>0
        orbit={(a*i,b*q) for a in [-1,1] for b in [-1,1] for i,q in [(j,k),(k,j)]}
        assert not P.keys()&orbit
        P.update({key:arb(r)/(data['den']*(4 if k else 2)) for key in orbit})
    assert sum(abs(x) for x in P.values())<arb('1.1')

    g=sum((4*i+1)*x*x for i,x in enumerate(a))
    g2=sum((4*i+1)**2*x*x for i,x in enumerate(a))
    mu=g+sum(x*corr(*k) for k,x in P.items())
    total=g2+2*sum(x*corr(j,k,True) for (j,k),x in P.items())
    total+=sum(x*y*corr(j+u,k+v) for (j,k),x in P.items() for (u,v),y in P.items())
    var=total-mu*mu
    assert var>0 and mu<2
    low=mu-var/(arb('3.9')-mu)
    # One extra ring and a bound on all subsequent shells.
    t=2*pi*19**2
    tail=arb('1e-81')
    assert (arb(539)/19-39*pi).exp()<arb('.5')
    assert 16*19*38**2*135*(-t/2+n*n/t).exp()*t**n/fac[-1]<tail
    e=tau=tail
    for j in range(1,19):
        for k in range(j+1):
            x=(4 if j==k or k==0 else 8)*abs(corr(j,k))
            e+=x
            tau+=(j+k)*x
    assert e<arb('1e-11') and tau<arb('6.5e-11')
    a0=(1-e).rsqrt()
    d=a0-1
    b0=d*g.sqrt()+pi.sqrt()*tau*a0**3
    high=mu+2*d*var.sqrt()+b0**2+arb('1.1')*d*d
    print('independent bounds',low.str(27),high.str(27))
    print('variance',var.str(15),'weighted defect',tau.str(12))
    assert arb('1.02037267018399506699')<low<high<arb('1.02037267018399506704')

if __name__=='__main__':
    assert __debug__
    run(json.loads(Path('candidate.json').read_text()))

