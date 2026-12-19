# Independent check of handoff 44: trade graph on 4x4 grids.
import itertools, collections
N=4
def box(r,c): return (r//2)*2+c//2
units=[[ (r,c) for c in range(4)] for r in range(4)]+[[(r,c) for r in range(4)] for c in range(4)]+[[(r,c) for r in range(4) for c in range(4) if box(r,c)==b] for b in range(4)]
# enumerate via row permutations
perms=list(itertools.permutations(range(4)))
grids=[]
for rows in itertools.product(perms,repeat=4):
    ok=all(len({rows[r][c] for r in range(4)})==4 for c in range(4)) and all(len({rows[r][c] for (r,c) in u})==4 for u in units[8:])
    if ok: grids.append(tuple(itertools.chain(*rows)))
print("grids",len(grids))
def neighbours(g):
    out=set()
    for a,b in itertools.combinations(range(4),2):
        # union-find over cells with a or b; each unit links its a-cell and b-cell
        par={i:i for i in range(16) if g[i] in (a,b)}
        def find(x):
            while par[x]!=x: par[x]=par[par[x]]; x=par[x]
            return x
        for u in units:
            ia=[r*4+c for r,c in u if g[r*4+c]==a][0]; ib=[r*4+c for r,c in u if g[r*4+c]==b][0]
            par[find(ia)]=find(ib)
        comps=collections.defaultdict(list)
        for x in par: comps[find(x)].append(x)
        for S in comps.values():
            h=list(g)
            for x in S: h[x]=b if g[x]==a else a
            out.add(tuple(h))
    return out
adj={g:neighbours(g) for g in grids}
assert all(g in adj[h] for g in grids for h in adj[g])
dists=collections.Counter(); ecc=collections.Counter(); degs=collections.Counter(len(v) for v in adj.values())
for s in grids:
    d={s:0};q=collections.deque([s])
    while q:
        x=q.popleft()
        for y in adj[x]:
            if y not in d: d[y]=d[x]+1;q.append(y)
    assert len(d)==288
    dist=tuple(sorted(collections.Counter(d.values()).items()))
    dists[dist]+=1; ecc[max(d.values())]+=1
print("degree distribution",dict(degs))
print("eccentricities",dict(ecc))
for k,v in dists.items(): print(v,"grids with distance distribution",k)
