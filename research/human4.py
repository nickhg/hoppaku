# Human method on 4x4: never break ANY finished pond. Stages: (1) finish any pond, (2) finish a pond adjacent to a finished one, (3) solve.
src=open('irreversible4.py').read().split("def rank(s)")[0]
exec(src)
from collections import Counter,deque
S=list(d); M={s:monos(s[1]) for s in S}
ADJ=[{0,1},{2,3},{0,2},{1,3}]
trap=[s for s in S if len(M[s])==2 and (M[s]=={0,3} or M[s]=={1,2})]
solvedset=set(s for s in S if len(M[s])==4)
T3=solvedset
T2=set(s for s in S if any(a<=M[s] for a in ADJ))          # two adjacent ponds finished (includes solved)
T1=set(s for s in S if len(M[s])>=1)
def dist(target,ok):
    e={s:0 for s in target};q=deque(target)
    while q:
        v=q.popleft()
        for u in N[v]:
            if u not in e and ok(u,v):e[u]=e[v]+1;q.append(u)
    return e
lock=lambda u,v:M[u]<=M[v]
forced=None
trapset=set(trap)
d1=dist(T1-trapset,lambda u,v:u not in trapset)
d1any=dist(T1,lambda u,v:True)
print('classes whose only shortest first-pond routes end in the trap:',sum(1 for s in S if s not in trapset and d1[s]>d1any[s]))      # nothing finished yet, so nothing to protect
d2=dist(T2,lock); d3=dist(T3,lock)
print("trap states (two diagonal ponds, unsolved):",len(trap))
print("stage 1 hist",sorted(Counter(d1.values()).items()),"reached",len(d1),"of",len(S)-len(trap))
s2=[s for s in T1 if s not in trap]
print("stage 2 from states with a pond finished (excluding trap): reachable",sum(s in d2 for s in s2),"of",len(s2),"hist",sorted(Counter(d2[s] for s in s2).items()))
print("stage 3 from two adjacent ponds: reachable",sum(s in d3 for s in T2),"of",len(T2),"hist",sorted(Counter(d3[s] for s in T2).items()))
def W(pick):
    w3={s:d3[s] for s in T2}
    w2={}
    for s in sorted((s for s in d2),key=lambda s:d2[s]):
        if d2[s]==0: w2[s]=w3[s]
        else: w2[s]=1+pick(w2[v] for v in N[s] if lock(s,v) and d2.get(v,99)==d2[s]-1)
    w1={}
    for s in sorted(d1,key=lambda s:d1[s]):
        if s in trap: continue
        if d1[s]==0: w1[s]=w2[s]
        else:
            c=[w1[v] for v in N[s] if d1.get(v,99)==d1[s]-1]
            w1[s]=1+pick(c)
    return w1
for name,pick in (("adversarial ties",max),("favorable ties",min)):
    w=W(pick);vals=list(w.values())
    print(name,"worst",max(vals),"attained by",vals.count(max(vals)),"mean %.3f"%(sum(vals)/len(vals)),"over",len(vals),"classes")
# can stage 1 land in the trap? (finishing a pond while the diagonal one is already... no: stage 1 starts with none finished)
# can greedy stage 2 be forced into the trap? states where EVERY shortest stage-2 step... check: any shortest stage-2 path passes through trap? (trap has no d2)
print("trap states have a stage-2 route:",sum(s in d2 for s in trap))
