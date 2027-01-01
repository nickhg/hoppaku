# Build L(p,alpha,beta) from formula (1) of Bryant-Maenhaut-Wanless, turn rows into symbols,
# and test whether the result is a Sudoku grid with p x p boxes.
import sys, itertools
from collections import Counter
p=int(sys.argv[1]); N=p*p
def L(al,be):
    M=[[None]*N for _ in range(N)]
    for a in range(p):
        for b in range(p):
            for c in range(p):
                for d in range(p):
                    if c==0: t=(a,(al*a+b+d)%p) if (al*a+b+d)%p else ((a+be*b)%p,0)
                    else:    t=((a+be*b+c)%p,0) if (b+d)%p==0 else ((a+c)%p,(b+d)%p)
                    M[a*p+b][c*p+d]=t
    return M
def cyc(M,i,j):
    pos={M[i][c]:c for c in range(N)}; c=0;n=0
    while True:
        c=pos[M[j][c]];n+=1
        if c==0: return n
def panham(M): return all(cyc(M,i,j)==N for i in range(N) for j in range(i))
def sudoku(M):
    # Sudoku row = column (c,d) of L: band c. Sudoku column = symbol (t1,t2) of L: stack t2. Symbol = row of L.
    G=[[None]*N for _ in range(N)]
    for r in range(N):
        for s in range(N):
            t1,t2=M[r][s]; G[s][t2*p+t1]=r
    ok=all(x is not None for row in G for x in row)
    for i in range(N):
        ok&=len(set(G[i]))==N and len({G[j][i] for j in range(N)})==N
        ok&=len({G[(i//p)*p+j//p][(i%p)*p+j%p] for j in range(N)})==N
    return G,ok
def ctype_inv(G):   # cycle types of row pairs and column pairs of the grid (symbols are Hamiltonian)
    def ct(M):
        out=Counter()
        for i,j in itertools.combinations(range(N),2):
            pos={M[i][c]:c for c in range(N)};seen=set();t=[]
            for c0 in range(N):
                if c0 in seen: continue
                c=c0;n=0
                while c not in seen: seen.add(c);c=pos[M[j][c]];n+=1
                t.append(n)
            out[tuple(sorted(t))]+=1
        return tuple(sorted(out.items()))
    return tuple(sorted([ct(G),ct([list(x) for x in zip(*G)])]))
for al in range(1,p):
    for be in range(1,p):
        if al*be%p==1: continue
        M=L(al,be); ph=panham(M); G,ok=sudoku(M)
        res=any(t*t%p==al*be%p for t in range(1,p))
        line=f'p={p} alpha={al} beta={be} alpha*beta {"residue" if res else "nonresidue"}: pan-Hamiltonian {ph}, Sudoku grid {ok}'
        if ph and ok and len(sys.argv)>2:
            if p==3: line+=' grid '+''.join(str(x+1) for row in G for x in row)
            else: line+=' inv#'+str(hash(ctype_inv(G))%100000)
        print(line)
