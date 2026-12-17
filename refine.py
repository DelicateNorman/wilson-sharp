"""Optional numerical search for short arbitrary-precision witnesses.
No outputs of this script are trusted by the certificate test."""
import json
import numpy as np
from scipy.special import gammaln,eval_genlaguerre

def block(j,k,count):
    n=4*np.arange(count)
    m,l=np.minimum.outer(n,n),np.maximum.outer(n,n)
    w=np.sqrt(2*np.pi)*(j+1j*k)
    x=abs(w)**2
    return (np.exp((-x+gammaln(m+1)-gammaln(l+1)+(l-m)*np.log(x))/2)*
            np.cos((l-m)*np.angle(w))*eval_genlaguerre(m,l-m,x))

def find(count,r2,trace=False):
    label=[(j,k) for j in range(1,int(r2**.5)+1) for k in range(j+1) if j*j+k*k<=r2]
    # The projection on indices divisible by 4 makes the two exchanged blocks equal.
    M=np.array([block(j,k,count) for j,k in label])
    energies=1+8*np.arange(count)
    p=np.zeros(len(label))
    for i in range(10):
        vals,y=np.linalg.eigh(np.diag(energies)+np.einsum('j,jkl->kl',p,M))
        u=y[:,0]*np.sign(y[0,0])
        a=M@u
        defect=a@u
        b=a@y[:,1:]
        hess=(2*b/(vals[1:]-vals[0]))@b.T
        if trace: print(i,vals[0],np.linalg.norm(defect),np.linalg.cond(hess))
        if np.linalg.norm(defect)<1e-15:break
        p+=np.linalg.solve(hess,defect)
    digits=10**17
    coeff=[round(float(digits*x)) if k==0 else 0 for x in u/u[0] for k in (0,1)][:-1]
    pots=[[j,k,round(float(x*digits/(2 if j!=k else 1)))] for (j,k),x in zip(label,p)]
    return dict(c=coeff,den=digits,V=pots)

def estimate(d):
    f=np.arange(-2048,2048)/64
    p=np.exp(-np.pi*f*f/2)
    q=0
    c=np.asarray(d['c'],float)
    c=c/np.linalg.norm(c)
    h,u=0,0
    for i in range(2*len(c)-1):
        if i%2==0:
            u=u+c[i//2]*p
            h=h+(1+2*i)*c[i//2]*p
        q,p=p,(np.sqrt(2*np.pi)*f*p-np.sqrt(i)*q)/np.sqrt(i+1)
    for j,k,b in d['V']:
        for l,m in {(j,k),(k,j)}:
            h+=b/d['den']*np.cos(2*np.pi*m*f)*(np.roll(u,l*128)+np.roll(u,-l*128))/2
    r=np.linalg.norm(h-(u@h/64)*u)/8
    z=np.fft.fft(u.reshape(32,2,64),axis=0)
    a=abs(np.fft.fft2((abs(z)**2).sum(axis=1)-1))/2048
    j,k=np.fft.fftfreq(32)*32,np.fft.fftfreq(64)*64
    t=(a*(abs(j[:,None])+abs(k))).sum()
    print(len(c),u@h/64,'residual',r,'weighted',t,'tail',c[-1])


if __name__=='__main__':
    trial=find(68,29,True)
    estimate(trial)
    with open('candidate.json','w') as f:
        json.dump(trial,f,indent=1)
        f.write('\n')

