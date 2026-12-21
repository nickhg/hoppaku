# Eppstein-Zhang family (arXiv:2607.05728, Section 4): sample members, check validity and the 27 six-cell trades.
import random, itertools, collections
random.seed(48)
LS=[]  # all 12 Latin squares of order 3 as 3x3 arrays of 0..2
for r0 in itertools.permutations(range(3)):
    for r1 in itertools.permutations(range(3)):
        for r2 in itertools.permutations(range(3)):
            if all(len({r0[c],r1[c],r2[c]})==3 for c in range(3)): LS.append((r0,r1,r2))
assert len(LS)==12
def member():
    digs=list(range(9)); random.shuffle(digs); D=[digs[0:3],digs[3:6],digs[6:9]]
    g=[[None]*9 for _ in range(9)]
    band=[random.choice(LS) for _ in range(3)]            # band[b][r][s] = subset index used by row r of block (b,s)
    squares=[]
    for s in range(3):
        for i in range(3):
            rows=[3*b+next(r for r in range(3) if band[b][r][s]==i) for b in range(3)]
            L=random.choice(LS)
            for a,r in enumerate(rows):
                for c in range(3): g[r][3*s+c]=D[i][L[a][c]]
            squares.append((rows,s,D[i]))
    return g,squares
def comps(g,a,b):
    cells=[(r,c) for r in range(9) for c in range(9) if g[r][c] in (a,b)]
    par={x:x for x in cells}
    def find(x):
        while par[x]!=x: x=par[x]
        return x
    for key in (lambda x:('r',x[0]),lambda x:('c',x[1]),lambda x:('b',x[0]//3,x[1]//3)):
        grp=collections.defaultdict(list)
        for x in cells: grp[key(x)].append(x)
        for v in grp.values(): assert len(v)==2; par[find(v[0])]=find(v[1])
    out=collections.defaultdict(list)
    for x in cells: out[find(x)].append(x)
    return [frozenset(v) for v in out.values()]
mn=10**9; iso=0
for t in range(4000):
    g,sq=member()
    assert all(len(set(row))==9 for row in g) and all(len({g[r][c] for r in range(9)})==9 for c in range(9))
    assert all(len({g[3*B+i][3*S+j] for i in range(3) for j in range(3)})==9 for B in range(3) for S in range(3))
    six=set(); allfull=True
    for a,b in itertools.combinations(range(9),2):
        cs=comps(g,a,b)
        if len(cs)>1: allfull=False
        for c in cs:
            if len(c)==6: six.add(c)
    iso+=allfull
    for rows,s,Di in sq:
        for a,b in itertools.combinations(Di,2):
            want=frozenset((r,3*s+c) for r in rows for c in range(3) if g[r][3*s+c] in (a,b))
            assert want in six
    mn=min(mn,len(six))
print("4000 members: all valid; each has the 27 predicted six-cell trades; min six-cell trades",mn,"; trade-isolated",iso)
