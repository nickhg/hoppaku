from math import comb,factorial
import itertools,random
def S(n,k): return int(k==0) if n==0 else (0 if k<=0 else k*S(n-1,k)+S(n-1,k-1))
def F(p):
    B=lambda k:factorial(k)*S(p,k)
    s=sum(comb(p+1,r)*comb(p+1-r,t)*B(r)*B(t) for r in range(2,p) for t in range(2,p+2-r))
    n=p**(2*p-2)*(p-1)**(2*p)*s;d=(p*p-1)*(p*p-p);assert n%d==0;return n//d
print([F(p) for p in (3,5,7)])
# independent: direct count of linear-part pairs by inclusion over forms
def direct(p):
    al=[(x,y) for x in range(p) for y in range(p) if x or y]
    dr=lambda w:p if w[0]==0 else w[1]*pow(w[0],-1,p)%p
    from collections import Counter
    c=Counter()
    c[frozenset()]=1
    for _ in range(p):
        n=Counter()
        for k,v in c.items():
            for w in al:n[k|{dr(w)}]+=v
        c=n
    t=sum(a*b for A,a in c.items() for B,b in c.items() if len(A)>1 and len(B)>1 and not A&B)
    return t*p**(2*p)//(p*p*(p*p-1)*(p*p-p))
print([direct(p) for p in (3,5,7)])
