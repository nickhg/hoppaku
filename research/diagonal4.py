src=open('human4.py').read().split("def W(pick)")[0]
import io,contextlib
with contextlib.redirect_stdout(io.StringIO()): exec(src)
from collections import Counter
print("diagonal classes:",len(trap))
print("optimal hops to solved from the diagonal case:",sorted(Counter(d[s] for s in trap).items()))
free=dist(T2,lambda u,v:True)   # to two adjacent ponds, any moves
print("hops from the diagonal case to two adjacent ponds finished (breaking allowed):",sorted(Counter(free[s] for s in trap).items()))
print("then last two (worst over reachable endpoints): diagonal-case total by 'reach two adjacent ponds fastest, then finish':")
tot=Counter()
for s in trap:
    # best and worst endpoint among shortest routes
    def rec(u,memo={}):
        if u in memo: return memo[u]
        if free[u]==0: r=(d3[u],d3[u])
        else:
            rs=[rec(v) for v in N[u] if free[v]==free[u]-1]
            r=(1+min(a for a,_ in rs),1+max(b for _,b in rs))
        memo[u]=r;return r
    tot[rec(s)]+=1
print(sorted(tot.items()))
# first hop out of the diagonal case: does it keep one of the two ponds?
keep=Counter()
for s in trap:
    best=[v for v in N[s] if d[v]==d[s]-1]
    keep[max(len(M[v]&M[s]) for v in best)]+=1
print("ponds kept by the best first hop out of the diagonal case:",sorted(keep.items()))
# the 280: cost of entering the diagonal case instead of going around it
w=0;c=Counter()
for s in S:
    if s in trapset: continue
    if d1[s]>d1any[s]:
        c[(d1any[s],d1[s])]+=1
print("280 classes: (hops to first pond through the diagonal case, hops going around it):",sorted(c.items()))
