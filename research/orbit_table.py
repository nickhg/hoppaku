# cc, 30 Dec 2026: per-orbit data for the 127 orbits of trade-isolated 9x9 grids, computed independently of wc's programs.
# usage: python3 orbit_table.py reps.txt orbits_cc.txt wanless_classes.txt
import sys,itertools
from sympy.combinatorics import Permutation,PermutationGroup
reps=[l.split()[-1] for l in open(sys.argv[1]) if l[0]!='#' and len(l.split()[-1])==81]
sizes=[int(l.split()[0]) for l in open(sys.argv[2])]
assert len(reps)==127==len(sizes)
def cells(G,d):return [(r,c) for r in range(9) for c in range(9) if G[r][c]==d]
def sgn3(p):return 1 if sum(1 for i in range(3) for j in range(i) if p[j]>p[i])%2==0 else -1
def profile(G):
    # stack s: symbol d sends box index (band) to column index in the stack; k = number of symbols/3 with an even map... count even maps /3
    prof=[]
    for s in range(3):
        ev=0
        for d in range(1,10):
            p=[None]*3
            for (r,c) in cells(G,d):
                if c//3==s:p[r//3]=c%3
            ev+=sgn3(p)==1
        assert ev%3==0;prof.append(ev//3)
    for b in range(3):
        ev=0
        for d in range(1,10):
            p=[None]*3
            for (r,c) in cells(G,d):
                if r//3==b:p[c//3]=r%3
            ev+=sgn3(p)==1
        assert ev%3==0;prof.append(ev//3)
    return prof
def comps(G,a,b,use_box):
    A=cells(G,a);B=cells(G,b);n=A+B;par=list(range(18))
    def f(x):
        while par[x]!=x:par[x]=par[par[x]];x=par[x]
        return x
    for i,(r,c) in enumerate(A):
        for j,(r2,c2) in enumerate(B):
            if r==r2 or c==c2 or (use_box and r//3==r2//3 and c//3==c2//3):par[f(i)]=f(9+j)
    return len({f(x) for x in range(18)})
def boxperm(G,a,b,mode):
    # global exchange of a,b: the a-tile of a box goes to the b-cell in its row (mode 0) or column (mode 1)
    A=cells(G,a);B=cells(G,b);img=list(range(9))
    for (r,c) in A:
        (r2,c2)=[x for x in B if x[mode]==(r,c)[mode]][0];img[(r//3)*3+c//3]=(r2//3)*3+c2//3
    return img
def canon_iso(L):
    # canonical form of a Latin square in which rows i,j form one cycle, under row, column and symbol permutations
    best=None
    for i in range(9):
        for j in range(9):
            if i==j:continue
            # permutation: symbol in row i -> symbol in row j, column by column; follow columns c -> column where row i has L[j][c]
            posi={L[i][c]:c for c in range(9)}
            for c0 in range(9):
                order=[c0]
                while True:
                    nx=posi[L[j][order[-1]]]
                    if nx==c0:break
                    order.append(nx)
                if len(order)!=9:return None
                sym={L[i][order[k]]:k for k in range(9)}
                M=[[sym[L[r][order[k]]] for k in range(9)] for r in range(9)]
                M.sort()
                t=tuple(itertools.chain.from_iterable(M))
                if best is None or t<best:best=t
    return best
def rowham(L):
    for i in range(9):
        for j in range(i):
            posi={L[i][c]:c for c in range(9)};c=0;n=0
            while True:
                c=posi[L[j][c]];n+=1
                if c==0:break
            if n!=9:return False
    return True
def colsym(L):  # conjugate exchanging columns and symbols
    M=[[0]*9 for _ in range(9)]
    for r in range(9):
        for c in range(9):M[r][L[r][c]]=c
    return M
def canon_main(L):
    cs=[canon_iso(X) for X in (L,colsym(L)) if rowham(X)]
    return min(cs) if cs else None
# Wanless's 37 classes
W={}
for l in open(sys.argv[3]):
    if l[0]=='#' or not l.strip():continue
    k,rest=l.split(None,1);rows=rest.split()
    L=[list(range(9))]+[[r+1]+[int(ch)-1 for ch in rows[r]] for r in range(8)]
    assert all(sorted(x)==list(range(9)) for x in L) and all(sorted(L[r][c] for r in range(9))==list(range(9)) for c in range(9))
    assert rowham(L),k
    W[canon_main(L)]=int(k)
assert len(W)==37
out=[];tot={}
for q,g in enumerate(reps):
    G=[[int(g[r*9+c]) for c in range(9)] for r in range(9)]
    P=profile(G);mixed=sum(1 for k in P if k in (1,2))
    pairs=list(itertools.combinations(range(1,10),2))
    assert all(comps(G,a,b,True)==1 for a,b in pairs)
    ham=sum(1 for a,b in pairs if comps(G,a,b,False)==1)
    gens=[Permutation(boxperm(G,a,b,m)) for a,b in pairs for m in (0,1)]
    order=PermutationGroup(gens).order()
    odd=any(p.is_odd for p in gens)
    cls=None
    if ham==36:
        L=[[0]*9 for _ in range(9)]           # rows <-> symbols: L[s][c]=r
        for r in range(9):
            for c in range(9):L[G[r][c]-1][c]=r
        assert rowham(L);cls=W.get(canon_main(L),'not in list')
    out.append((mixed,sizes[q],order,ham,cls,P,g))
    t=tot.setdefault(mixed,[0,0]);t[0]+=1;t[1]+=sizes[q]
print('mixed coordinates: orbits, grids')
for m in sorted(tot):print(' ',m,tot[m][0],tot[m][1])
print('  total',sum(v[0] for v in tot.values()),sum(v[1] for v in tot.values()))
S9=362880
for name,sel in (('all',lambda o:True),('extreme',lambda o:o[0]==0),('mixed',lambda o:o[0]>0)):
    for G_,nm in ((S9,'S9'),(S9//2,'A9')):
        x=[o for o in out if sel(o) and o[2]==G_];print(name,'box group',nm,': orbits',len(x),'grids',sum(o[1] for o in x))
print('box groups other than A9,S9:',sum(1 for o in out if o[2] not in (S9,S9//2)))
print('symbol-Hamiltonian orbits:',sum(1 for o in out if o[3]==36),'grids',sum(o[1] for o in out if o[3]==36))
for o in sorted(o for o in out if o[3]==36):print('  class',o[4],'mixed',o[0],'size',o[1],'box group','S9' if o[2]==S9 else 'A9',o[5])
print('Hamiltonian pairs among the other orbits: min',min(o[3] for o in out if o[3]<36),'max',max(o[3] for o in out if o[3]<36))
print('extreme orbits, Hamiltonian pairs:',sorted(o[3] for o in out if o[0]==0))
six=[o for o in out if o[0]==6];print('six mixed:',[(o[1],o[3],o[4],o[5],o[6]) for o in six])
import json;json.dump(out,open('orbit_table.json','w'))
