# Handoff 91 check (cc): count the trade-isolated affine grids modulo symbol relabeling by
# enumerating every array of p nonzero linear forms (no formula), for p = 3 and 5.
from itertools import product
from collections import Counter
for p in (3,5):
    forms=[(x,y) for x in range(p) for y in range(p) if x or y]
    d=[1<<(p if w[0]==0 else w[1]*pow(w[0],-1,p)%p) for w in forms]
    cnt=Counter()                       # arrays of p forms, by the set of their directions
    for t in product(range(len(forms)),repeat=p):
        m=0
        for i in t:m|=d[i]
        cnt[m]+=1
    two=lambda m:bin(m).count('1')>=2
    tot=sum(a*b for m,a in cnt.items() for n,b in cnt.items() if m&n==0 and two(m) and two(n))
    tot*=p**(2*p)                       # the constants
    aff=p*p*(p*p-1)*(p*p-p)             # affine relabelings
    assert tot%aff==0
    print(p,tot//aff)
