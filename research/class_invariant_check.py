# Independent of canon_main: a main-class invariant from cycle types only.
import sys, itertools, json
from collections import Counter
def rowsof(L): return L
def colsq(L): return [[L[r][c] for r in range(9)] for c in range(9)]          # lines = columns
def symsq(L):                                                                  # lines = symbols: M[s][c]=r
    M=[[0]*9 for _ in range(9)]
    for r in range(9):
        for c in range(9): M[L[r][c]][c]=r
    return M
def ctypes(M):
    out=Counter()
    for i,j in itertools.combinations(range(9),2):
        pos={M[i][c]:c for c in range(9)}; seen=set(); t=[]
        for c0 in range(9):
            if c0 in seen: continue
            c=c0;n=0
            while c not in seen:
                seen.add(c); c=pos[M[j][c]]; n+=1
            t.append(n)
        out[tuple(sorted(t))]+=1
    return tuple(sorted(out.items()))
def inv(L):
    assert ctypes(L)==(((9,),36),), 'not row-Hamiltonian'
    return tuple(sorted([ctypes(colsq(L)),ctypes(symsq(L))]))
W={}
for l in open(sys.argv[1]):
    if l[0]=='#' or not l.strip(): continue
    k,rest=l.split(None,1); rows=rest.split()
    L=[list(range(9))]+[[r+1]+[int(ch)-1 for ch in rows[r]] for r in range(8)]
    W[int(k)]=inv(L)
byinv={}
for k,v in W.items(): byinv.setdefault(v,[]).append(k)
print('Wanless classes:',len(W),'distinct invariants:',len(byinv))
for g in sys.argv[2:]:
    G=[[int(g[r*9+c]) for c in range(9)] for r in range(9)]
    L=[[0]*9 for _ in range(9)]
    for r in range(9):
        for c in range(9): L[G[r][c]-1][c]=r
    print(g[:18],'... matches classes',byinv.get(inv(L)))
