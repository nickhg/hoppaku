#!/usr/bin/env python3
"""Box group of random NON-isolated grids of the all-even extreme 9x9 profile (table decomposition:
symbol i sits in box (band b, stack s) at row (s+g_b(i))%3, column (b+f_s(i))%3; f_0=x, g_0=y; every (f_s,g_b) orthogonal).
Checks the claim that the box group of the component is A_9 for every such grid, without using the component census:
 case A (some pair of symbols has stack differences f_s(u)-f_s(v) not all equal, or the same for bands) and
 case B (f_s = f_0 + const for all s, or the same for bands) are counted separately, and case B grids are also forced.
usage: extreme_boxgroup.py [samples] [seed]     (needs SymPy; imports boxgroup.py)"""
import sys, random
from itertools import product
from math import factorial
import boxgroup as bg
n=int(sys.argv[1]) if len(sys.argv)>1 else 200; random.seed(int(sys.argv[2]) if len(sys.argv)>2 else 1)
X=[i//3 for i in range(9)];Y=[i%3 for i in range(9)]
def orth(f,g): return len({(f[i],g[i]) for i in range(9)})==9
allf=list(product(range(3),repeat=9))
F=[f for f in allf if orth(f,Y)];G=[g for g in allf if orth(X,g)]
def grid(f,g):
    out=[None]*81
    for i in range(9):
        for b in range(3):
            for s in range(3):
                out[(3*b+(s+g[b][i])%3)*9+3*s+(b+f[s][i])%3]=i
    assert None not in out; return tuple(out)
def const_diff(f): return all(len({(f[s][u]-f[s][v])%3 for s in range(3)})==1 for u in range(9) for v in range(9))
def inj(f): return len(set(zip(*f)))==9
def ball_group(g,cap=2000):
    seen={g};q=[g];gens=set();k=0;o=1
    while q and k<cap:
        h=q.pop(0);k+=1;a,nb=bg.bijections(h,3,3);gens|=a;o=bg.order(gens,9)
        assert all(bg.sign(p)==1 for p in a)
        if o==factorial(9)//2: break
        for x in nb:
            m={d:i for i,d in enumerate(x[:9])};x=tuple(m[d] for d in x)
            if x not in seen: seen.add(x);q.append(x)
    return o,k
def draw(caseB):
    while True:
        if caseB:
            c1,c2=random.randrange(3),random.randrange(3); f=[X,[(x+c1)%3 for x in X],[(x+c2)%3 for x in X]]
        else: f=[X,random.choice(F),random.choice(F)]
        g=[Y,random.choice(G),random.choice(G)]
        if all(orth(a,b) for a in f for b in g): return f,g
res={}
for caseB in (False,True):
    done=0
    while done<n:
        f,g=draw(caseB)
        if inj(f) and inj(g): continue          # isolated: handled by the affine argument
        kind=('B' if const_diff(f) or const_diff(g) else 'A')
        o,k=ball_group(grid(f,g)); done+=1
        res[(kind,o)]=res.get((kind,o),0)+1; res[('grids used, max',kind)]=max(res.get(('grids used, max',kind),0),k)
print("non-isolated all-even grids, 9!/2 =",factorial(9)//2)
for k in sorted(res,key=str): print(" ",k,res[k])
