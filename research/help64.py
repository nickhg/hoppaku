# Own check of handoffs 61 and 63 (exchange rule, partner numbers, help levels) on the 4x4 board.
# Run from research/ (uses nd4.py for the grids and moves only).  No code shared with wc's scripts.
import collections,itertools,sys
sys.argv=['x']; exec(open('nd4.py').read().split('print("== Table')[0])
C=collections.Counter
h=lambda vals:sorted(C(vals).items())
ADJP=[(0,1,0),(2,3,0),(0,2,1),(1,3,1)]      # pond pair, mode (0 Rows: left-right, 1 Columns: top-bottom)
# every trade with its component: (a,b,S,newgrid,[pairs per mode])
def trades(g):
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
            hh=list(g)
            for x in S: hh[x]=a+b-g[x]
            out.append((a,b,frozenset(S),tuple(hh),[tuple(p for p in link[4*m:4*m+4] if p[0] in S) for m in range(3)]))
    return out
TR={g:trades(g) for g in grids}
# ---- 1. exchange rule
ok=True; sizes=C()
for g in grids:
    for a,b,S,hh,pm in TR[g]:
        assert all(BOX[x]==BOX[y] for x,y in pm[2])                  # Boxes: nobody changes pond
        for m in (0,1):
            cross=[(x,y) for x,y in pm[m] if BOX[x]!=BOX[y]]
            byp=collections.defaultdict(list)
            for x,y in cross: byp[frozenset((BOX[x],BOX[y]))].append((x,y))
            for pp,l in byp.items():
                if tuple(sorted(pp)) not in [(X,Y) for X,Y,mm in ADJP if mm==m]: ok=False
                # exactly the a-frog and b-frog of each pond cross
                mv=sorted((g[z],BOX[z]) for x,y in l for z in (x,y))
                X,Y=sorted(pp)
                if mv!=sorted([(a,X),(b,X),(a,Y),(b,Y)]): ok=False
            sizes[(len(S),'RC'[m],len(byp))]+=1
print("exchange rule holds for every trade of every grid:",ok)
print("  (component size, mode, pond pairs that trade):",sorted(sizes.items()))
# ---- 2. classification by position inside the ponds
def rel(g,X,a,b):
    pa=next(i for i in range(16) if BOX[i]==X and g[i]==a); pb=next(i for i in range(16) if BOX[i]==X and g[i]==b)
    return 'row' if pa//4==pb//4 else 'col' if pa%4==pb%4 else 'diag'
def status(g,X,Y,m,a,b):
    """none / small (4 frogs move) / clean8 (8 move, 4 change pond) / double"""
    for a2,b2,S,hh,pm in TR[g]:
        if (a2,b2)!=(a,b): continue
        cross=[(x,y) for x,y in pm[m] if BOX[x]!=BOX[y]]
        if any({BOX[x],BOX[y]}=={X,Y} for x,y in cross):
            return 'double' if len(cross)==4 else ('small' if len(S)==4 else 'clean8')
    return 'none'
tab=C(); tot=C()
for g in grids:
    for X,Y,m in ADJP:
        for a,b in itertools.combinations(range(4),2):
            st=status(g,X,Y,m,a,b); tot[st]+=1
            r=tuple(sorted((rel(g,X,a,b),rel(g,Y,a,b))))
            if m==0: r=tuple(sorted({'row':'col','col':'row','diag':'diag'}[x] for x in r))   # Rows: swap the words
            tab[(r,st)]+=1
print("wanted trade (pond pair, two numbers), all grids:",dict(tot))
print("classification, in Columns words (for Rows swap row/col):")
for k in sorted(tab): print("  ",k,tab[k])
# ---- 3. set-up hops (any trade played in Boxes mode) before a clean / a small trade
nbg={g:[(a,b,S,hh) for a,b,S,hh,pm in TR[g]] for g in grids}
def setup(goodset):
    res=C(); rule=C()
    for g in grids:
        for X,Y,m in ADJP:
            for a,b in itertools.combinations(range(4),2):
                if status(g,X,Y,m,a,b) in goodset: res[0]+=1; continue
                d={g:0}; q=collections.deque([g]); found=None
                while q and found is None:
                    u=q.popleft()
                    for _,_,_,v in nbg[u]:
                        if v not in d:
                            d[v]=d[u]+1
                            if status(v,X,Y,m,a,b) in goodset: found=d[v]; break
                            q.append(v)
                res[found]+=1
    return res
print("set-up hops before a clean trade (small or clean8):",sorted(setup({"small","clean8"}).items()))
print("set-up hops before a small trade:",sorted(setup({'small'}).items()))
# the visible rule for small trades: in pond X, hop b with the number sitting beside a (Columns) / above-below a (Rows)
def beside(g,X,a,m):
    pa=next(i for i in range(16) if BOX[i]==X and g[i]==a)
    r,c=divmod(pa,4)
    return g[4*r+(c^1)] if m==1 else g[4*(r^1)+c]
rule=C()
for g in grids:
    for X,Y,m in ADJP:
        for a,b in itertools.combinations(range(4),2):
            if status(g,X,Y,m,a,b)=='small': continue
            want='row' if m==1 else 'col'
            relX,relY=rel(g,X,a,b),rel(g,Y,a,b)
            # candidate hops: (b, number beside a) or (a, number beside b), in pond X or in pond Y
            cands=set()
            for P in (X,Y):
                if rel(g,P,a,b)!=want:
                    cands.add(frozenset((b,beside(g,P,a,m)))); cands.add(frozenset((a,beside(g,P,b,m))))
            one=False; fixes_one=False
            for a2,b2,S,v in nbg[g]:
                if frozenset((a2,b2)) in cands:
                    if status(v,X,Y,m,a,b)=='small': one=True
            anyone=any(status(v,X,Y,m,a,b)=='small' for _,_,_,v in nbg[g])
            rule[(tuple(sorted((relX,relY))) if m==1 else tuple(sorted({'row':'col','col':'row','diag':'diag'}[x] for x in (relX,relY))),
                  'rule hop works' if one else ('other single hop works' if anyone else 'needs two'))]+=1
print("small-trade set-up, by starting picture (Columns words) and whether the visible rule gives it in one hop:")
for k in sorted(rule): print("  ",k,rule[k])
# ---- 4. help levels on the 82,944 classes
def canon(g,col):
    rl=[0]*4
    for c in range(4): rl[g[c]]=c
    g2=tuple(rl[v] for v in g)
    m={}; c2=[]
    for v in col:
        if v not in m: m[v]=len(m)
        c2.append(m[v])
    return (g2,tuple(c2))
def cat(S,pairs):
    cross=sum(BOX[x]!=BOX[y] for x,y in pairs)
    return 0 if cross==0 else 3 if cross==4 else (1 if len(S)==4 else 2)
start={canon(g,tuple(BOX)) for g in grids}
allc=set(start); q=collections.deque(start); NB={}; nmoves={}
while q:
    s=q.popleft(); g,col=s; nb={}; lst=[]
    for a,b,S,hh,pm in TR[g]:
        for m in range(3):
            t=canon(hh,apply(col,pm[m])); k=cat(S,pm[m])
            nb[t]=min(nb.get(t,9),k); lst.append((t,k))
            if t not in allc: allc.add(t); q.append(t)
    NB[s]=nb; nmoves[s]=lst
print("classes",len(allc))
M={s:frozenset(b for b in range(4) if mono(s[1],b)) for s in allc}
ADJ=[frozenset(p) for p in ((0,1),(2,3),(0,2),(1,3))]
solved={s for s in allc if len(M[s])==4}
diag={s for s in allc if M[s] in (frozenset((0,3)),frozenset((1,2)))}
two={s for s in allc if any(a<=M[s] for a in ADJ)}
one={s for s in allc if M[s]}
def bfs(target,ok):
    d={s:0 for s in target}; q=collections.deque(target)
    while q:
        v=q.popleft()
        for u in NB[v]:                      # symmetric relation; the move is u -> v with category NB[u][v]
            if u not in d and ok(u,v,NB[u][v]): d[u]=d[v]+1; q.append(u)
    return d
opt=bfs(solved,lambda u,v,k:True)
LV={}
for name,mx in (("Simple",1),("Intermediate",2),("Any hop",3)):
    ok1=lambda u,v,k,mx=mx:k<=mx
    ok2=lambda u,v,k,mx=mx:k<=mx and M[u]<=M[v]
    dopt=bfs(solved,ok1); d1=bfs(one,ok1); d2=bfs(two,ok2); d3=bfs(solved,ok2); fd=bfs(two,ok1)
    LV[mx]=(ok1,ok2,d1,d2,d3,fd)
    s2=[s for s in one if s not in diag]
    print(name,": solvable",len(dopt)==len(allc),"| optimal worst",max(dopt.values()),"mean %.3f"%(sum(dopt.values())/len(dopt)),"hist",h(dopt.values()))
    print("   stage 1",h(d1.values())[1:],"| stage 2",h(d2[s] for s in s2)[1:],"all reach",all(s in d2 for s in s2),"| stage 3",h(d3[s] for s in two)[1:],"all reach",all(s in d3 for s in two),"| diagonal to side-by-side",h(fd[s] for s in diag))
    for nm,pick in (("bad ties",max),("good ties",min)):
        # (a) wc's accounting: stage 1 steered away from diagonal ponds, diagonal classes left out
        w2={}
        for s in sorted(d2,key=d2.get):
            w2[s]=d3[s] if d2[s]==0 else 1+pick(w2[v] for v in NB[s] if ok2(s,v,NB[s][v]) and d2.get(v,99)==d2[s]-1)
        w1={}
        for s in sorted(d1,key=d1.get):
            if s in diag: continue
            if d1[s]==0: w1[s]=w2[s]
            else:
                c=[w1[v] for v in NB[s] if ok1(s,v,NB[s][v]) and d1.get(v,99)==d1[s]-1 and v in w1]
                if c: w1[s]=1+pick(c)
        v=list(w1.values())
        # (b) as the game plays: any first pond; diagonal case goes by a shortest route to side-by-side ponds
        wd={}
        for s in sorted(fd,key=fd.get):
            wd[s]=d3[s] if fd[s]==0 else 1+pick(wd[t] for t in NB[s] if ok1(s,t,NB[s][t]) and fd[t]==fd[s]-1)
        g1={}
        for s in sorted(d1,key=d1.get):
            g1[s]=(wd[s] if s in diag else w2[s]) if d1[s]==0 else 1+pick(g1[t] for t in NB[s] if ok1(s,t,NB[s][t]) and d1[t]==d1[s]-1)
        gv=list(g1.values())
        print("   %s: steered worst %d (%d classes) mean %.3f over %d | as played worst %d (%d classes) mean %.3f over %d | diagonal classes worst %d"%(
            nm,max(v),v.count(max(v)),sum(v)/len(v),len(v),max(gv),gv.count(max(gv)),sum(gv)/len(gv),len(gv),max(g1[s] for s in diag)))
    # is a best move also a method move of this level?
    res=collections.defaultdict(C)
    for s in allc:
        if s in solved: continue
        best=[v for v in NB[s] if opt[v]==opt[s]-1]
        if s in two: st=3; fit=lambda v:ok2(s,v,NB[s][v]) and d3.get(v,99)==d3[s]-1
        elif s in diag: st='D'; fit=lambda v:ok1(s,v,NB[s][v]) and fd[v]==fd[s]-1
        elif M[s]: st=2; fit=lambda v:ok2(s,v,NB[s][v]) and d2.get(v,99)==d2[s]-1
        else: st=1; fit=lambda v:ok1(s,v,NB[s][v]) and d1[v]==d1[s]-1
        res[st][any(fit(v) for v in best)]+=1
    print("   a best move is also a method move:",[(st,res[st][True],res[st][True]+res[st][False]) for st in (1,2,3,'D')])
# diagonal-partner trades usable after the first pond
n=sum(1 for s in allc if len(M[s])==1 for t,k in nmoves[s] if k==2 and M[s]<=M[t])
n2=sum(1 for s in allc if len(M[s])==1 for t in NB[s] if NB[s][t]==2 and M[s]<=M[t])
print("category-2 hops from one-pond classes that keep the pond: moves",n,"class edges",n2)
# double trades never needed once a pond is finished?
ok2i=LV[2][1]; ok2a=LV[3][1]
print("stage 2 and 3 distances equal, Intermediate vs any hop:",all(LV[2][3].get(s)==LV[3][3].get(s) for s in one if s not in diag),all(LV[2][4].get(s)==LV[3][4].get(s) for s in two))
