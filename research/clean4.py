# Teach-me with "clean" hops only: a hop either keeps every frog in its pond, or trades exactly four frogs between two neighbouring ponds.
src=open('irreversible4.py').read().split("def nbrs(s)")[0]
import io,contextlib
exec(src)
from collections import Counter,deque
def nbrs2(s):
    g,col=s;out={}
    for h,pairs in MV[g]:
        cross=sum(1 for x,y in pairs if box[x]!=box[y])
        c=list(col)
        for x,y in pairs:c[x],c[y]=c[y],c[x]
        t=canon(h,c)
        out[t]=min(out.get(t,9),cross)     # cross = 0 (in-pond), 2 (clean trade), 4 (double)
    return out
def monos(col): return frozenset(b for b in range(4) if len({col[i] for i in range(16) if box[i]==b})==1)
solved=set()
for g in grids:
    if g[:4]==(0,1,2,3): solved.add(canon(g,tuple(box)))
N={};d={s:0 for s in solved};q=deque(solved)
while q:
    s=q.popleft();N[s]=nbrs2(s)
    for t in N[s]:
        if t not in d:d[t]=d[s]+1;q.append(t)
S=list(d);M={s:monos(s[1]) for s in S}
ADJ=[{0,1},{2,3},{0,2},{1,3}]
diag=set(s for s in S if len(M[s])==2 and M[s] in ({0,3},{1,2}))
T3=set(s for s in S if len(M[s])==4);T2=set(s for s in S if any(a<=M[s] for a in ADJ));T1=set(s for s in S if len(M[s])>=1)
def dist(target,ok):
    e={s:0 for s in target};q=deque(target)
    while q:
        v=q.popleft()
        for u,cr in N[v].items():
            if u not in e and ok(u,v,cr):e[u]=e[v]+1;q.append(u)
    return e
clean=lambda u,v,cr:cr<=2
lockc=lambda u,v,cr:cr<=2 and M[u]<=M[v]
lock=lambda u,v,cr:M[u]<=M[v]
dc=dist(T3,clean)
print("clean hops only, optimal: reached",len(dc),"of",len(S),"hist",sorted(Counter(dc.values()).items()),"mean %.2f"%(sum(dc.values())/len(dc)))
print("  extra hops over the true optimum:",sorted(Counter(dc[s]-d[s] for s in S).items()))
for name,ok1,ok2 in (("all hops",lambda u,v,cr:True,lock),("clean hops only",clean,lockc)):
    d1=dist(T1,ok1);d2=dist(T2,ok2);d3=dist(T3,ok2)
    s2=[s for s in T1 if s not in diag]
    print(name,": stage 1 max",max(d1.values()),"mean %.2f"%(sum(d1.values())/len(d1)),
          "| stage 2 max",max(d2[s] for s in s2),"reach",sum(s in d2 for s in s2)==len(s2),
          "| stage 3 max",max(d3[s] for s in T2),"reach",all(s in d3 for s in T2))
    # greedy totals
    def W(pick):
        w3={s:d3[s] for s in T2};w2={}
        for s in sorted(d2,key=lambda s:d2[s]):
            w2[s]=w3[s] if d2[s]==0 else 1+pick(w2[v] for v,cr in N[s].items() if ok2(s,v,cr) and d2.get(v,99)==d2[s]-1)
        w1={}
        for s in sorted(d1,key=lambda s:d1[s]):
            if s in diag: continue
            if d1[s]==0: w1[s]=w2[s]
            else:
                c=[w1[v] for v,cr in N[s].items() if ok1(s,v,cr) and d1.get(v,99)==d1[s]-1 and v in w1]
                if c: w1[s]=1+pick(c)
        return w1
    for nm,p in (("bad ties",max),("good ties",min)):
        w=W(p);v=list(w.values());print("   stage-by-stage,",nm,": worst",max(v),"mean %.2f"%(sum(v)/len(v)),"classes",len(v))
