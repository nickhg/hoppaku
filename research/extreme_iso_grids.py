#!/usr/bin/env python3
"""List the 23,328 trade-isolated grids of the all-even extreme profile (modulo symbol relabeling),
from the table decomposition: symbol i=(x,y) sits in box (band b, stack s) at row (s+g_b(i))%3,
column (b+f_s(i))%3, with f_0=x, g_0=y and every (f_s,g_b) orthogonal.  Isolated iff no two symbols
agree in all three f's or in all three g's.  Writes 'name<TAB>grid' lines."""
import sys
from itertools import product
X=[i//3 for i in range(9)];Y=[i%3 for i in range(9)]
def orth(f,g): return len({(f[i],g[i]) for i in range(9)})==9
allf=list(product(range(3),repeat=9))
F=[f for f in allf if orth(f,Y)];G=[g for g in allf if orth(X,g)]
assert len(F)==len(G)==216
def inj(a,b,c): return len({(a[i],b[i],c[i]) for i in range(9)})==9
FP=[(a,b) for a in range(216) for b in range(216) if inj(X,F[a],F[b])]
GP=[(a,b) for a in range(216) for b in range(216) if inj(Y,G[a],G[b])]
C=[[orth(F[a],G[b]) for b in range(216)] for a in range(216)]
n=0
for f1,f2 in FP:
    for g1,g2 in GP:
        if C[f1][g1] and C[f1][g2] and C[f2][g1] and C[f2][g2]:
            f=[X,F[f1],F[f2]];g=[Y,G[g1],G[g2]];grid=[[0]*9 for _ in range(9)]
            for i in range(9):
                for b in range(3):
                    for s in range(3):
                        grid[3*b+(s+g[b][i])%3][3*s+(b+f[s][i])%3]=i+1
            n+=1
            print("ext%05d\t%s"%(n,"".join(str(v) for r in grid for v in r)))
print(len(FP),len(GP),n,file=sys.stderr)
