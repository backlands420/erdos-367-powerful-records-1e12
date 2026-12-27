# Own check for #367 records to 1e12: recompute B_2 by trial division, exact P and Q,
# check P column, strict increase of Q within each k, and that the record list per k is increasing in n.
import sys
from fractions import Fraction
def B2(m):
    r=1;p=2
    while p*p<=m:
        if m%p==0:
            a=0
            while m%p==0: m//=p;a+=1
            if a>=2: r*=p**a
        p+=1 if p==2 else 2
    return r
rows=[l.split() for l in open(sys.argv[1]) if l.strip()]
prev={};bad=0;new=0
for k,n,q,e,P in rows:
    k=int(k);n=int(n);P=int(P)
    if n>10**11 or len(sys.argv)>2:
        PP=1
        for i in range(k): PP*=B2(n+i)
        if PP!=P: bad+=1; print('P mismatch',k,n)
        new+=n>10**11
    Q=Fraction(P,n*n)
    if k in prev and not (Q>prev[k][1] and n>prev[k][0]): bad+=1; print('not a record',k,n)
    prev[k]=(n,Q)
print('rows',len(rows),'new rows rechecked',new,'problems',bad)
