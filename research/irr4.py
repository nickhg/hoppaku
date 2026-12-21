# Own check of handoff 48 A (irreversible stages), on the 82,944 classes.
import collections,sys
src=open('nd4_staged.py').read().split('def monoset')[0]
exec(src)
solved=[s for s in allc if all(mono(s[1],b) for b in range(4))]
def bfs(ok):
    d={s:0 for s in solved}; q=collections.deque(solved)
    while q:
        v=q.popleft()
        for u in NB[v]:
            if u not in d and ok(u,v): d[u]=d[v]+1; q.append(u)   # move u -> v
    return d
M={s:frozenset(b for b in range(4) if mono(s[1],b)) for s in allc}
def rank(s):
    m=M[s]; return 3 if len(m)==4 else 2 if {0,1}<=m else 1 if 0 in m else 0
R={s:rank(s) for s in allc}
d=bfs(lambda u,v:True); print("classes",len(d),"hist",[v for k,v in sorted(collections.Counter(d.values()).items())])
e=bfs(lambda u,v:R[v]>=R[u]); print("irreversible stages: reached",len(e),"worse",sum(e[s]>d[s] for s in e),"max",max(e.values()))
f=bfs(lambda u,v:M[u]<=M[v]); bad=[s for s in allc if s not in f]
print("lock every finished box: reached",len(f),"unreachable",len(bad),dict(collections.Counter(tuple(sorted(M[s])) for s in bad)),"worse",sum(f[s]>d[s] for s in f),"max",max(f.values()))
