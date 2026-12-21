from itertools import permutations
from collections import deque,Counter
src=open('never_disturb4.py').read().split("def run(done)")[0]
exec(src)
def canon(g,col):
    rs={g[i]:i for i in range(4)}
    g2=tuple(rs[v] for v in g)
    m={};c2=[]
    for v in col:
        if v not in m:m[v]=len(m)
        c2.append(m[v])
    return g2,tuple(c2)
def nbrs(s):
    g,col=s;out=set()
    for h,pairs in MV[g]:
        c=list(col)
        for x,y in pairs:c[x],c[y]=c[y],c[x]
        out.add(canon(h,c))
    return out
def monos(col): return frozenset(b for b in range(4) if len({col[i] for i in range(16) if box[i]==b})==1)
solved=set()
for g in grids:
    if g[:4]==(0,1,2,3): solved.add(canon(g,tuple(box)))
d={s:0 for s in solved};q=deque(solved);N={}
while q:
    s=q.popleft();N[s]=nbrs(s)
    for t in N[s]:
        if t not in d:d[t]=d[s]+1;q.append(t)
print(len(d),sorted(Counter(d.values()).items()))
def rank(s):
    m=monos(s[1])
    return 3 if len(m)==4 else 2 if {0,1}<=m else 1 if 0 in m else 0
R={s:rank(s) for s in d}; M={s:monos(s[1]) for s in d}
def rbfs(ok):
    e={s:0 for s in solved};q=deque(solved)
    while q:
        v=q.popleft()
        for u in N[v]:
            if u not in e and ok(u,v):e[u]=e[v]+1;q.append(u)
    return e
e=rbfs(lambda u,v:R[v]>=R[u])
print("irreversible stages: reached",len(e),"worse than optimum:",sum(e[s]>d[s] for s in e),"max",max(e.values()))
f=rbfs(lambda u,v:M[u]<=M[v])
bad=[s for s in d if s not in f]
print("lock every finished box: reached",len(f),"unreachable",len(bad),Counter(tuple(sorted(M[s])) for s in bad),"worse:",sum(f[s]>d[s] for s in f),"max",max(f.values()))
