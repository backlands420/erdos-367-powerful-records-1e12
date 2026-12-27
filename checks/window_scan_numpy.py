import sys,math,numpy as np
from sympy import primerange
# independent window scan: Q_k(n) for n in [lo,hi) via numpy, B2 by p^a sieve (exact ints in float64 log + int64 products)
def scan(lo,hi,K=8):
    m=hi-lo+K; r=int((hi+K)**0.5)+2
    B=np.ones(m,dtype=np.int64)
    for p in primerange(2,r+1):
        q=p*p
        while q<hi+K:
            s=(-lo)%q
            idx=np.arange(s,m,q)
            if q==p*p: B[idx]*=q
            else: B[idx]*=p
            q*=p
    L=np.log(B.astype(np.float64))
    out={}
    for k in range(2,K+1):
        S=sum(L[i:i+(hi-lo)] for i in range(k))
        t=S-2*np.log(np.arange(lo,hi,dtype=np.float64))
        j=int(t.argmax()); out[k]=(lo+j,float(t[j]))
    return out
for ln in sys.argv[1:]:
    n=int(ln); lo=n-2*10**6; hi=n+10**6
    o=scan(lo,hi)
    print(n,{k:v[0] for k,v in o.items() if abs(v[0]-n)<=8 or True} )
