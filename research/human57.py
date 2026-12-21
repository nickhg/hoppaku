# Own check of handoff 57, B3 (the three-stage method on 4x4), on the 82,944 free-goal classes.
# Run from research/ (uses nd4.py and nd4_staged.py for the model only).
import collections,sys
src=open('nd4_staged.py').read().split('def monoset')[0]
exec(src)
C=collections.Counter
M={s:frozenset(b for b in range(4) if mono(s[1],b)) for s in allc}
ADJ=[frozenset(p) for p in ((0,1),(2,3),(0,2),(1,3))]
solved={s for s in allc if len(M[s])==4}
diag={s for s in allc if M[s] in (frozenset((0,3)),frozenset((1,2)))}
two={s for s in allc if any(a<=M[s] for a in ADJ)}          # two side-by-side ponds (or solved)
one={s for s in allc if M[s]}
def bfs(target,ok=lambda u,v:True):
    d={s:0 for s in target}; q=collections.deque(target)
    while q:
        v=q.popleft()
        for u in NB[v]:
            if u not in d and ok(u,v): d[u]=d[v]+1; q.append(u)   # the move is u -> v
    return d
keep=lambda u,v:M[u]<=M[v]
opt=bfs(solved)
h=lambda vals:sorted(C(vals).items())
print("diagonal classes",len(diag))
# 1. any pond first, every finished pond protected
d1=bfs(one-diag,lambda u,v:u not in diag)
d1any=bfs(one)
d2=bfs(two,keep); d3=bfs(solved,keep)
print("stage 1",h(d1.values()),"classes",len(d1))
s2=[s for s in one if s not in diag]
print("stage 2",h(d2[s] for s in s2),"all reachable",all(s in d2 for s in s2))
print("stage 3",h(d3[s] for s in two),"all reachable",all(s in d3 for s in two))
for name,pick in (("bad ties",max),("good ties",min)):
    w2={}
    for s in sorted(d2,key=d2.get):
        w2[s]=d3[s] if d2[s]==0 else 1+pick(w2[v] for v in NB[s] if keep(s,v) and d2.get(v,99)==d2[s]-1)
    w1={}
    for s in sorted(d1,key=d1.get):
        if s in diag: continue
        w1[s]=w2[s] if d1[s]==0 else 1+pick(w1[v] for v in NB[s] if v not in diag and d1.get(v,99)==d1[s]-1)
    v=list(w1.values())
    print(name,"worst",max(v),"attained by",v.count(max(v)),"mean %.3f"%(sum(v)/len(v)),"classes",len(v))
# 2. the diagonal case
print("diagonal: optimal",h(opt[s] for s in diag))
free2=bfs(two)
print("diagonal: hops to two side-by-side ponds",h(free2[s] for s in diag))
memo={}
def worst(u):
    if u not in memo:
        memo[u]=d3[u] if free2[u]==0 else 1+max(worst(v) for v in NB[u] if free2[v]==free2[u]-1)
    return memo[u]
print("diagonal: method total, worst choice of route",h(worst(s) for s in diag))
via=[s for s in allc if s not in diag and d1[s]>d1any[s]]
print("classes whose quickest first pond finishes two diagonal ponds:",len(via),h((d1any[s],d1[s]) for s in via))
# total for those if they take the diagonal route: d1any + worst diagonal total over the diagonal states reachable on shortest routes
def viaworst(u,memo2={}):
    if u not in memo2:
        if d1any[u]==0: memo2[u]=worst(u) if u in diag else None
        else:
            r=[viaworst(v) for v in NB[u] if d1any[v]==d1any[u]-1]; r=[x for x in r if x is not None]
            memo2[u]=1+max(r) if r else None
    return memo2[u]
print("  total if they go through the diagonal case, worst:",max(viaworst(s) for s in via))
# 3. what a player can see
def cnt(col,b): return C(col[i] for i in range(16) if BOX[i]==b)
t1=collections.defaultdict(C)
for s in allc:
    if M[s]: continue
    Cb=[cnt(s[1],b) for b in range(4)]
    tt=any(Cb[x][c]==2 and Cb[y][c]==2 for x,y in ((0,1),(2,3),(0,2),(1,3)) for c in range(4))
    three=any(max(c.values())==3 for c in Cb)
    t1[(tt,three)][d1any[s]]+=1
print("stage 1 (two-and-two between neighbours?, a three somewhere?) -> hops 1..4")
for k in sorted(t1): print("  ",k,[t1[k][i] for i in range(1,5)])
t2=collections.defaultdict(C)
for s in one:
    if len(M[s])!=1: continue
    f=next(iter(M[s])); nb=[b for b in range(4) if b!=f and b!=3-f]
    k=sum(max(cnt(s[1],b).values())==3 for b in nb)
    t2[k][d2[s]]+=1
print("stage 2 (number of neighbouring ponds with a three) -> hops 1..5")
for k in sorted(t2): print("  ",k,[t2[k][i] for i in range(1,6)])
t3=C()
for s in two:
    if s in solved: continue
    un=[b for b in range(4) if b not in M[s]]
    t3[(tuple(sorted(max(cnt(s[1],b).values()) for b in un)),d3[s])]+=1
print("stage 3 (largest groups in the two open ponds, hops)",sorted(t3.items()))
# 4. best moves that fit the pattern
res=collections.defaultdict(C)
for s in allc:
    if s in solved: continue
    best=[v for v in NB[s] if opt[v]==opt[s]-1]
    if s in two: st=3; fit=lambda v:keep(s,v) and d3[v]==d3[s]-1
    elif s in diag: st='D'; fit=lambda v:free2[v]==free2[s]-1
    elif M[s]: st=2; fit=lambda v:keep(s,v) and v in d2 and d2[v]==d2[s]-1
    else: st=1; fit=lambda v:d1any[v]==d1any[s]-1
    res[st][any(fit(v) for v in best)]+=1
for st in (1,2,3,'D'):
    c=res[st]; print("stage",st,"positions",c[True]+c[False],"a best move fits",c[True],"(%.1f%%)"%(100*c[True]/(c[True]+c[False])))
# extra: from stage 2 on, does following the method (any tie) ever lengthen the solution?  i.e. is the method total == optimal?
# 5. The method exactly as a player follows it (no steering in stage 1): stage 1 = quickest first pond of any kind;
#    if that leaves two diagonal ponds, take a 2-hop route to two side-by-side ponds; then stages 2 and 3 as above.
print("stage 1 (any first pond, no steering)",h(d1any.values()))
for name,pick in (("bad ties",max),("good ties",min)):
    wd={}
    for s in sorted(free2,key=free2.get):
        wd[s]=d3[s] if free2[s]==0 else 1+pick(wd[v] for v in NB[s] if free2[v]==free2[s]-1)
    w2={}
    for s in sorted(d2,key=d2.get):
        w2[s]=d3[s] if d2[s]==0 else 1+pick(w2[v] for v in NB[s] if keep(s,v) and d2.get(v,99)==d2[s]-1)
    def after(s): return wd[s] if s in diag else w2[s]
    w1={}
    for s in sorted(d1any,key=d1any.get):
        w1[s]=after(s) if d1any[s]==0 else 1+pick(w1[v] for v in NB[s] if d1any[v]==d1any[s]-1)
    v=list(w1.values())
    print(name,"worst",max(v),"attained by",v.count(max(v)),"mean %.3f"%(sum(v)/len(v)),"classes",len(v),"| diagonal classes: worst",max(w1[s] for s in diag),
          "| from one pond on: worst",max(w1[s] for s in one),"| equal to optimal from one pond on (non-diagonal):",sum(w1[s]==opt[s] for s in one if s not in diag),"of",len(one)-len(diag))
print("mean optimal %.3f"%(sum(opt.values())/len(opt)))
