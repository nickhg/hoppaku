src=open('human4.py').read().split("def W(pick)")[0]
import io,contextlib
with contextlib.redirect_stdout(io.StringIO()): exec(src)
from collections import Counter
d1any=dist(T1,lambda u,v:True)
free2=dist(T2,lambda u,v:True)
def stage(s):
    m=M[s]
    if len(m)==4: return None
    if any(a<=m for a in ADJ): return 3
    if s in trapset: return 'D'
    if len(m)>=1: return 2
    return 1
def sd(s,st):
    return {1:d1any,2:d2,3:d3,'D':free2}[st][s]
def fits(s,v,st):
    # v is a train-me move from s: makes progress on the stage goal and breaks no finished pond (except in the diagonal case)
    if st=='D': return free2[v]==free2[s]-1
    if not M[s]<=M[v]: return False
    if st==1: return d1any[v]==d1any[s]-1
    if st==2: return v in d2 and d2[v]==d2[s]-1
    return d3[v]==d3[s]-1
res={}
for s in S:
    st=stage(s)
    if st is None: continue
    best=[v for v in N[s] if d[v]==d[s]-1]
    both=any(fits(s,v,st) for v in best)
    res.setdefault(st,Counter())[both]+=1
for st in (1,2,3,'D'):
    c=res[st];print("stage",st,": positions",c[True]+c[False],"| a best move also fits the pattern:",c[True],"(%.1f%%)"%(100*c[True]/(c[True]+c[False])),"| none does:",c[False])
tot=sum(c[True] for c in res.values());al=sum(sum(c.values()) for c in res.values())
print("all:",tot,"of",al,"(%.1f%%)"%(100*tot/al))
