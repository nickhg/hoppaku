# Cost of help levels. Category of a hop: 0 = no frog changes pond; 1 = small trade (4 frogs move, partners side by side / stacked in both ponds);
# 2 = 8 frogs move but only 4 change pond (diagonal partners, clean); 3 = 8 frogs change pond (double).
src=open('irreversible4.py').read().split("def nbrs(s)")[0]
exec(src)
from collections import Counter,deque
def nbrs2(s):
    g,col=s;out={}
    for h,pairs in MV[g]:
        cross=sum(1 for x,y in pairs if box[x]!=box[y]);size=2*len(pairs)
        cat=0 if cross==0 else 3 if cross==4 else (1 if size==4 else 2)
        c=list(col)
        for x,y in pairs:c[x],c[y]=c[y],c[x]
        t=canon(h,c);out[t]=min(out.get(t,9),cat)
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
for name,mx in (("Simple (small trades only)",1),("Intermediate (+ diagonal partners)",2),("Any hop",3)):
    ok1=lambda u,v,cr,mx=mx:cr<=mx
    ok2=lambda u,v,cr,mx=mx:cr<=mx and M[u]<=M[v]
    dopt=dist(T3,ok1);d1=dist(T1,ok1);d2=dist(T2,ok2);d3=dist(T3,ok2);fd=dist(T2,ok1)
    s2=[s for s in T1 if s not in diag]
    print(name)
    print("  solvable:",len(dopt)==len(S),"| optimal worst",max(dopt.values()),"mean %.2f"%(sum(dopt.values())/len(dopt)))
    print("  stage maxima:",max(d1.values()),max(d2[s] for s in s2) if all(s in d2 for s in s2) else "unreachable",max(d3[s] for s in T2) if all(s in d3 for s in T2) else "unreachable",
          "| diagonal case to side-by-side:",max(fd[s] for s in diag))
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
        w=W(p);v=list(w.values());print("  stage-by-stage,",nm,": worst",max(v),"mean %.2f"%(sum(v)/len(v)))
