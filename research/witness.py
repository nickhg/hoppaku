# Task 2: for each profile of an isolated grid, find a NON-isolated grid with the same profile.
# Method: blank 3 or 4 random symbols of the isolated grid, refill at random, keep a refill with
# identical profile that has a pair with >1 conjugate component (i.e. admits a proper trade).
import sys, random
sys.path.insert(0,'.')
from indep_verify import parse,is_valid,profile,pair_components,units_of
random.seed(44)
def refill(g,syms):
    g=g[:]; holes=[i for i,v in enumerate(g) if v in syms]
    for i in holes: g[i]=0
    random.shuffle(holes)
    def ok(i,v):
        r,c,b=units_of(i)
        for j in range(81):
            if g[j]==v:
                r2,c2,b2=units_of(j)
                if r==r2 or c==c2 or b==b2: return False
        return True
    def rec(k):
        if k==len(holes): return True
        # most-constrained hole first
        best=None
        for i in holes:
            if g[i]==0:
                cand=[v for v in syms if ok(i,v)]
                if best is None or len(cand)<len(best[1]): best=(i,cand)
        i,cand=best; random.shuffle(cand)
        for v in cand:
            g[i]=v
            if rec(k+1): return True
        g[i]=0; return False
    return g if rec(0) else None
done={}; lines=[l.split() for l in open(sys.argv[1]) if l.strip()]
for t in lines:
    s=t[-1]; g=parse(s); p=profile(g)
    if p in done: continue
    for attempt in range(4000):
        h=refill(g,set(random.sample(range(1,10),random.choice((3,4)))))
        if h is None or h==g or profile(h)!=p: continue
        assert is_valid(h)
        proper=[(a,b) for a in range(1,10) for b in range(a+1,10) if len(pair_components(h,a,b))>1]
        if proper:
            done[p]=(''.join(map(str,h)),proper[0],attempt); break
    else: print("NO WITNESS for",p)
with open('nonisolated_witnesses.txt','w') as f:
    for p,(s,pr,_) in sorted(done.items()): f.write("profile (%s) proper-trade-pair %s  %s\n"%(','.join(map(str,p)),pr,s))
print(len(done),"profiles with a non-isolated witness, of",len({profile(parse(t[-1])) for t in lines}))
