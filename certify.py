"""One finite step of the evaluation algorithm. Not a verifier for arbitrary proofs."""
import json,sys
from pathlib import Path
from fractions import Fraction as F
from math import factorial
from flint import arb
from direct import setup, need, orbit, V, energy, unit, H, plain

def inputs(obj):
    need(type(obj) is dict and set(obj)=={'c','den','V'},'fields')
    c,n,t=obj['c'],obj['den'],obj['V']
    need(type(n) is int and n>0,'denominator')
    need(type(c) is list and c and all(type(x) is int for x in c) and any(c),'direction')
    need(type(t) is list,'potential')
    B={}
    for row in t:
        need(type(row) is list and len(row)==3 and all(type(x) is int for x in row),'orbit')
        i,j,k=row
        need(i>=j>=0 and i+j>0 and (i,j) not in B,'indices')
        B[i,j]=B[j,i]=F(k,n)
    P=orbit(B)
    diff=sum((P.get(k,0)-V.get(k,0))**2 for k in set(P)|set(V))
    need(diff<F(1,10000),'potential distance')
    return c,P

def bound(obj,l,bits):
    # For the supplied file P has exchange symmetry. The Hermite direction need
    # not have Fourier symmetry; all sign orbits of the density are included.
    setup(bits)
    c,P=inputs(obj)
    N=len(c)
    n=2*N-2
    pi=arb.pi()
    t=2*pi*l*l
    need(l>=1 and t>2*n+1 and (arb(2*n+3)/l-pi*(2*l+1)).exp()<arb('.5'),'tail ratio')
    tail=16*l*(2*l)**2*N*(-t/2+n*n/t).exp()*t**n/factorial(n)
    need(tail<1,'tail size')
    a=unit(c)
    d,m,r2=energy(a,arb(0),P)
    beta=arb('3.55')
    need(0<m<beta and r2.upper()>=0,'Temple test')
    low=m-r2.upper()/(beta-m)

    eta=tau=tail
    for i in range(l):
        for j in range(l):
            if i+j==0:continue
            z=abs(d.K('p','p',i,j))*(4 if i*j else 2)
            eta+=z
            tau+=(i+j)*z
    eta,tau=eta.upper(),tau.upper()
    need(eta<1,'density not separated')
    dist=(1-eta).rsqrt()-1
    form=dist*plain(a,H(a)).sqrt()+pi.sqrt()*tau*(1-eta).rsqrt()**3
    high=m+2*r2.upper().sqrt()*dist+arb('2.25')*form**2
    gap=high.upper()-low.lower()
    need(gap>0 and gap.is_finite(),'gap')
    err=form+(gap/arb('.52')).sqrt()+arb('1.021').sqrt()*gap/arb('.52')
    return low.lower(),high.upper(),err.upper(),[m,r2,eta,tau,tail]

if __name__=='__main__':
    obj=json.loads(Path(sys.argv[1] if len(sys.argv)>1 else 'candidate.json').read_text())
    l,bits=(map(int,sys.argv[2:4]) if len(sys.argv)==4 else (18,1536))
    lo,hi,err,data=bound(obj,l,bits)
    print('lower',lo.str(33),'upper',hi.str(33))
    print('window form error',err.str(12))
    print('m, r^2, eta, tau, tail:',*[x.str(12) for x in data])

