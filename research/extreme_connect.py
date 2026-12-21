#!/usr/bin/env python3
"""Own check of the hand proof that all non-isolated grids of the all-even extreme 9x9 profile are trade-connected.
Tables: symbol i sits in box (band b, stack s) at row (s+g_b(i))%3, column (b+f_s(i))%3; every (f_s,g_b) orthogonal.
From a random non-isolated grid: (1) make the stack maps have equal fibers (at most 2 trades each for f_1, f_2),
(2) make g_1=g_2=g_0, (3) make f_1=f_2=f_0.  Every step is checked to be an elementary trade by the general trade
generator of boxgroup.py (which knows nothing about tables), and the end grid is Grid B up to symbol relabeling.
usage: extreme_connect.py [samples] [seed]"""
import sys, random
from itertools import product
import boxgroup as bg
n=int(sys.argv[1]) if len(sys.argv)>1 else 2000; random.seed(int(sys.argv[2]) if len(sys.argv)>2 else 1)
X=tuple(i//3 for i in range(9));Y=tuple(i%3 for i in range(9))
def orth(f,g): return len(set(zip(f,g)))==9
allf=list(product(range(3),repeat=9))
FS=[f for f in allf if orth(f,Y)];GS=[g for g in allf if orth(X,g)]
def grid(f,g):
    out=[None]*81
    for i in range(9):
        for b in range(3):
            for s in range(3):
                out[(3*b+(s+g[b][i])%3)*9+3*s+(b+f[s][i])%3]=i
    return tuple(out)
def norm(x): m={d:i for i,d in enumerate(x[:9])}; return tuple(m[d] for d in x)
BN=norm(grid([X,X,X],[Y,Y,Y]))
class Walk:
    def __init__(s,f,g,flip): s.f=[list(a) for a in f]; s.g=[list(a) for a in g]; s.flip=flip; s.steps=0
    def cur(s):
        # flip: the roles of stacks and bands are exchanged (transpose the grid)
        return grid(s.g,s.f) if s.flip else grid(s.f,s.g)
    def swap(s,table,j,a,b):
        old=s.cur(); t=table[j]; assert t[a]!=t[b]; t[a],t[b]=t[b],t[a]; new=s.cur(); s.steps+=1
        diff=[i for i in range(81) if old[i]!=new[i]]
        assert len(diff)==6 and new in bg.bijections(old,3,3)[1], "not an elementary trade"
def same_fibers(u,v): return len(set(zip(u,v)))==3
def forced_pair(u,v,hs):
    """two symbols with different u and different v that agree under every h"""
    c=[(a,b) for a in range(9) for b in range(a) if u[a]!=u[b] and v[a]!=v[b] and all(h[a]==h[b] for h in hs)]
    return c
def run(f,g):
    injF=len(set(zip(*f)))==9; injG=len(set(zip(*g)))==9
    if injF and injG: return None
    w=Walk(g,f,True) if injF else Walk(f,g,False)
    f,g=w.f,w.g
    for j in (1,2):
        k=0
        while not same_fibers(f[0],f[j]):
            # try each candidate pair; the proof says some pair brings the fibers together within two trades
            best=None
            for a,b in forced_pair(f[0],f[j],g):
                t=list(f[j]); t[a],t[b]=t[b],t[a]
                score=len(set(zip(f[0],t)))
                if best is None or score<best[0]: best=(score,a,b)
            assert best, "no pair"
            w.swap(f,j,best[1],best[2]); k+=1; assert k<=2
    for tab,ref in ((g,f),(f,g)):
        for j in (1,2):
            for a in range(9):
                if tab[j][a]!=tab[0][a]:
                    b=next(d for d in range(9) if ref[0][d]==ref[0][a] and tab[j][d]==tab[0][a])
                    w.swap(tab,j,a,b)
    assert f[0]==f[1]==f[2] and g[0]==g[1]==g[2]
    end=norm(w.cur()); 
    # Grid B up to relabeling (and, in the flipped case, its transpose, which is again Grid B up to relabeling)
    assert end==BN or end==norm(tuple(BN[9*(i%9)+i//9] for i in range(81))), "not Grid B"
    return w.steps
hist={}; iso=0; done=0
while done<n:
    f=[X,random.choice(FS),random.choice(FS)]; g=[Y,random.choice(GS),random.choice(GS)]
    if not all(orth(a,b) for a in f for b in g): continue
    r=run(f,g)
    if r is None: iso+=1; continue
    done+=1; hist[r]=hist.get(r,0)+1
print("non-isolated grids brought to Grid B:",done,"| isolated skipped:",iso,"| every step an elementary trade of six cells")
print("trades used: max",max(hist),"| histogram",sorted(hist.items()))
