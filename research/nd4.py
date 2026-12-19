# Independent check of handoff 45 (never-disturb, 4x4). Own code; no code shared with never_disturb4.py.
import itertools, collections
BOX=[(i//8)*2+(i%4)//2 for i in range(16)]
UNITS=[[4*r+c for c in range(4)] for r in range(4)]+[[4*r+c for r in range(4)] for c in range(4)]+[[i for i in range(16) if BOX[i]==b] for b in range(4)]
P4=list(itertools.permutations(range(4)))
grids=[]
for rows in itertools.product(P4,repeat=4):
    g=tuple(itertools.chain(*rows))
    if all(len({g[i] for i in u})==4 for u in UNITS): grids.append(g)
assert len(grids)==288
def moves(g):
    out=[]
    for a,b in itertools.combinations(range(4),2):
        par={i:i for i in range(16) if g[i] in (a,b)}
        def find(x):
            while par[x]!=x: x=par[x]
            return x
        link=[]
        for u in UNITS:
            ia=next(i for i in u if g[i]==a); ib=next(i for i in u if g[i]==b)
            link.append((ia,ib)); par[find(ia)]=find(ib)
        comps=collections.defaultdict(set)
        for x in par: comps[find(x)].add(x)
        for S in comps.values():
            h=list(g)
            for x in S: h[x]=a+b-g[x]
            h=tuple(h)
            for mode in range(3):   # rows, cols, boxes: tiles swap along that unit's matching
                sw=tuple((ia,ib) for (ia,ib) in link[4*mode:4*mode+4] if ia in S)
                out.append((h,sw))
    return out
MV={g:moves(g) for g in grids}
def apply(col,sw):
    c=list(col)
    for x,y in sw: c[x],c[y]=c[y],c[x]
    return tuple(c)
def mono(col,b): return len({col[i] for i in range(16) if BOX[i]==b})==1
def sgn(p):
    return (-1)**sum(p[i]>p[j] for i in range(4) for j in range(i+1,4))
def eps(g,col):
    e=1
    for d in range(4):
        sig=[0]*4
        for i in range(16):
            if g[i]==d: sig[BOX[i]]=col[i]
        e*=sgn(sig)
    return e
def proper_states(K):
    """all labelled eps=+1 proper positions in which every box b of K is entirely colour b"""
    res=[]
    opts=[p for p in P4 if all(p[b]==b for b in K)]
    for g in grids:
        cells=[[0]*4 for _ in range(4)]
        for i in range(16): cells[g[i]][BOX[i]]=i
        for sigs in itertools.product(opts,repeat=4):
            if sgn(sigs[0])*sgn(sigs[1])*sgn(sigs[2])*sgn(sigs[3])!=1: continue
            col=[0]*16
            for d in range(4):
                for b in range(4): col[cells[d][b]]=sigs[d][b]
            res.append((g,tuple(col)))
    return res
def keeps(col,K): return all(col[i]==BOX[i] for i in range(16) if BOX[i] in K)
def bfs(sources,K):
    d={s:0 for s in sources}; q=collections.deque(sources)
    while q:
        s=q.popleft(); g,col=s
        for h,sw in MV[g]:
            c=apply(col,sw)
            if not keeps(c,K): continue
            t=(h,c)
            if t not in d: d[t]=d[s]+1; q.append(t)
    return d
hist=lambda d,dom=None: [v for k,v in sorted(collections.Counter(d.values() if dom is None else (d[s] for s in dom)).items())]
print("== Table: finishing without disturbing K")
for K in ([0],[0,1],[0,2],[0,3],[0,1,2]):
    S=proper_states(K); solved=[s for s in S if all(mono(s[1],b) for b in range(4))]
    d=bfs(solved,K); assert set(d)<=set(S)
    print(" K=%s solvable(eps=+1) %d, solved %d, finishable %d, dist %s"%(K,len(S),len(solved),len(d),hist(d)))
print("== Second pond with pond 0 never disturbed")
S1=proper_states([0])
D={}
for label,T in (("some adjacent (1 or 2)",(1,2)),("named pond 1",(1,)),("named pond 2",(2,)),("any incl. diagonal",(1,2,3)),("diagonal pond 3 only",(3,))):
    src=[s for s in S1 if any(mono(s[1],b) for b in T)]
    d=bfs(src,[0]); D[label]=d
    print(" %-24s reached %d of %d, dist %s"%(label,len(d),len(S1),hist(d)))
d=D["some adjacent (1 or 2)"]
def maxc(col,b): return max(collections.Counter(col[i] for i in range(16) if BOX[i]==b).values())
for k in (1,2,3,4,5):
    cc=collections.Counter((maxc(s[1],1),maxc(s[1],2)) for s,v in d.items() if v==k)
    print(" dist",k,"(max same-colour count in pond 1, pond 2):",sorted(cc.items()))
# general three-of-a-colour claim over ALL positions reachable... check on S1 neighbours: a box with 3 of a colour never completed by one move (any move, even disturbing)
bad=0
for s in S1:
    g,col=s
    three=[b for b in (1,2,3) if maxc(col,b)==3]
    if not three: continue
    for h,sw in MV[g]:
        c=apply(col,sw)
        if any(mono(c,b) for b in three): bad+=1
print(" one-move completions of a box holding three of a colour (pond 0 done, any move):",bad)
