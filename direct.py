"""Gaussian polynomial integration, independent of verify.py's matrix recurrence.
Use real even polynomials times exp(-X^2/2), X = sqrt(pi) f.
"""
from flint import arb, acb, arb_poly, acb_poly, ctx
from math import factorial
from functools import lru_cache
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import json

def need(test,why):
    if not test:
        raise ValueError(why)

def dec(x):
    return arb(x.numerator)/int(x.denominator)

def setup(bits):
    ctx.prec=bits
    hermite.cache_clear()
    weight.cache_clear()

# Explicit Hermite formula rather than a raising or lowering recurrence.
@lru_cache(None)
def hermite(n):
    norm=arb(2**n*factorial(n)).rsqrt()
    a=[arb(0)]*(n+1)
    for j in range(n//2+1):
        m=n-2*j
        a[m]=(-1)**j*2**m*(factorial(n)//(factorial(j)*factorial(m)))*norm
    return arb_poly(a)

def poly(c):
    return sum((hermite(2*i)*v for i,v in enumerate(c) if v!=0),arb_poly())

X=arb_poly([0,1])

def H(p):
    dp=p.derivative()
    return p+2*X*dp-dp.derivative()

def L(p):
    return 2*X*X*p-H(p)

@lru_cache(None)
def weight(i):
    return arb(factorial(2*i))/(4**i*factorial(i))

def moment(p):
    return sum((p[2*i].real*weight(i) for i in range(p.degree()//2+1)),arb(0))

def plain(p,q):
    return moment(p*q)

def unit(c):
    v=poly(c)
    return v*plain(v,v).rsqrt()

class Integrals:
    def __init__(self,**vecs):
        self.p=vecs
        self.pi=arb.pi()
        self.cache={}

    def K(self,a,b,j=0,k=0):
        # Even real vectors imply equality of real parts under either sign flip.
        key=(min(a,b),max(a,b),abs(j),abs(k))
        if key not in self.cache:
            z=acb(abs(j),abs(k))*self.pi.sqrt()
            A=acb_poly(self.p[a])(acb_poly([z,1]))
            B=acb_poly(self.p[b])(acb_poly([-z.conjugate(),1]))
            self.cache[key]=moment(A*B)*(-self.pi*(j*j+k*k)).exp()
        return self.cache[key]

    def pair(self,a,P,b,Q):
        # Pair *all* translated and modulated terms before integration.
        out=arb(0)
        for (j,k),x in P.items():
            for (l,m),y in Q.items():
                out+=dec(x*y)*self.K(a,b,l-j,m-k)
        return out

I={(0,0):F(1)}

def orbit(terms):
    ans={}
    for (a,b),v in terms.items():
        directions=set(product([a,-a],[b,-b]))
        for key in directions:
            ans[key]=F(v)/len(directions)
    return ans

V=orbit({(0,1):'.4689576',(1,0):'.4689576',(1,1):'.11042868',
         (0,2):'-.0118604',(2,0):'-.0118604',(1,2):'-.00232644',
         (2,1):'-.00232644',(2,2):'-.00011003',(0,3):'.00020371',
         (3,0):'.00020371',(1,3):'.00005348',(3,1):'.00005348'})
V1=orbit({(1,0):'-.85',(0,1):'.85'})


def energy(p,s,P):
    h=H(p)+s*L(p)
    d=Integrals(p=p,h=h)
    mean=d.K('p','h')+d.pair('p',I,'p',P)
    d.p['r']=h-mean*p
    r2=d.K('r','r')+2*d.pair('r',I,'p',P)+d.pair('p',P,'p',P)
    return d,mean,r2


def audit():
    setup(768)
    rows=json.loads(Path('witness.json').read_text())
    c=rows[0][1]
    p=unit(c)
    need(all(x==0 for x in c[1::2]),'symmetry')
    need(plain(p,hermite(0))>arb('.998') and plain(p,H(p))<arb('1.03'),'direction')
    d,mu,var=energy(p,arb(0),V)
    need(arb('1.0203726701839')<mu<arb('1.0203726701840'),'mean')
    need(0<var<arb('1e-12'),'variance')
    low=mu-var/(arb('3.8')-mu)
    need(low>arb('1.0203726701835'),'lower')
    # Use shells through 13 inclusive instead of 12; charge the rest separately.
    pi=arb.pi()
    t=392*pi
    shell=8*14*28**2*60*t**118/factorial(118)*(-t/2+118**2/t).exp()
    need(2*shell<arb('1e-52') and arb(239)/14-29*pi < -1,'tail')
    sums=[arb('1e-52')]*3
    for j,k in product(range(-13,14),repeat=2):
        if j==k==0: continue
        m=abs(d.K('p','p',j,k))
        sums=[a+b*m for a,b in zip(sums,[1,abs(j)+abs(k),j*j+k*k])]
    need(all(x<arb(b) for x,b in zip(sums,['1.8e-7','8.15e-7','2e-5'])),'density')
    e,tau,_=sums
    a=(1-e).rsqrt()
    inc=2*var.sqrt()*(a-1)+((a-1)*plain(p,H(p)).sqrt()+pi.sqrt()*tau*a**3)**2+arb('1.2')*(a-1)**2
    need(inc<arb('3e-12') and mu+inc<arb('1.0203726701865'),'upper')
    print('direct balanced',low.str(22),(mu+inc).str(22),'second weight',sums[-1].str(12))


    v=poly([0,-2143,0,825,0,320,0,83])*arb('.0001')
    hv=H(v)
    lu=L(p)
    g=Integrals(u=p,v=v,r=hv-mu*v+lu)
    terms=[('v',V),('u',V1),('r',I)]
    r2=sum(g.pair(x,P,y,Q) for x,P in terms for y,Q in terms)
    q=plain(v,hv-mu*v+2*lu)+g.pair('v',I,'v',V)+2*g.pair('v',I,'u',V1)
    need(plain(v,hv)<arb('.4') and q>arb('-.32') and 0<r2<arb('.01'),'four modes')
    print('direct scale',q.str(15),r2.str(15))
    pts=[]
    for j,c in rows:
        if j<8092:continue
        s=F(j,10**6)
        a=dec(s)
        Q={key:x+s*V1.get(key,0) for key,x in V.items()}
        need(sum(map(abs,Q.values()))<F(6,5),'outer norm')
        _,m,r=energy(unit(c),a,Q)
        gap=5*(1-a*a).sqrt()-arb('1.2')-m
        need(gap>0 and r>=0,'gap or variance')
        pts.append((a,m-r/gap))
    nodes=[j for j,_ in rows if j>=8092]
    need(nodes[0]==8092 and nodes[-1]==600000,'outer coverage')
    margins=[]
    for ((s,y),(t,z)) in zip(pts,pts[1:]):
        need(s<t,'node order')
        u=(s+t)/2
        for x,b in [(s,y),(t,z)]:
            margins.append(b*(1-u*u).sqrt()-arb('1.020373')*(1-u*x))
    need(min(margins)>0 and 1+(-pi).exp()>arb('1.020373'),'tangents')
    print(len(pts),'outer nodes; least scaled margin',min(margins).str(14))

if __name__=='__main__':
    audit()

