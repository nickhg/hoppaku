# Stage-greedy box-by-box bounds on the 82,944 free-goal classes (first row fixed, colours relabelled).
import collections,sys
sys.argv=['x']; exec(open('nd4.py').read().split('print("== Table')[0])
def canon(g,col):
    rl=[0]*4
    for c in range(4): rl[g[c]]=c
    g2=tuple(rl[v] for v in g)
    m={}; c2=[]
    for v in col:
        if v not in m: m[v]=len(m)
        c2.append(m[v])
    return (g2,tuple(c2))
home=tuple(BOX)
start={canon(g,home) for g in grids}
allc=set(start); q=collections.deque(start); NB={}
while q:
    s=q.popleft(); g,col=s; nb=set()
    for h,sw in MV[g]:
        t=canon(h,apply(col,sw)); nb.add(t)
        if t not in allc: allc.add(t); q.append(t)
    NB[s]=nb
print("classes",len(allc))
def monoset(s,K): return all(mono(s[1],b) for b in K)
def stage(dom,target,K):
    """restricted BFS inside dom: edges whose endpoints both keep boxes K monochromatic"""
    d={s:0 for s in dom if target(s)}; q=collections.deque(d)
    while q:
        s=q.popleft()
        for t in NB[s]:
            if t in dom and t not in d: d[t]=d[s]+1; q.append(t)
    return d
# NOTE: in the quotient "keeps K monochromatic" is checked on states, as in the paper's Variant B.
def run(first, second_rule, label):
    dom1=allc
    d1=stage(dom1,lambda s:monoset(s,[first]),[])
    S1={s for s in allc if monoset(s,[first])}
    adj=[b for b in range(4) if b!=first and b!=3-first]
    if second_rule=='named': tg2=lambda s:monoset(s,[adj[0]])
    else: tg2=lambda s:any(monoset(s,[b]) for b in adj)
    d2=stage(S1,tg2,[first])
    # stage 3: from each stage-2 endpoint, keep both finished boxes
    d3={}
    for b in adj:
        Sb={s for s in S1 if monoset(s,[b])}
        d=stage(Sb,lambda s:monoset(s,[0,1,2,3]),[first,b])
        for s,v in d.items(): d3[s]=min(v,d3.get(s,99)) if s in d3 else v
    assert len(d2)==len(S1)
    h=lambda d:[v for k,v in sorted(collections.Counter(d.values()).items())]
    ends2=[s for s in d2 if d2[s]==0]; assert all(s in d3 for s in ends2)
    m1,m2,m3=max(d1.values()),max(d2.values()),max(d3[s] for s in ends2)
    print(label,": m1,m2,m3 =",m1,m2,m3," sum",m1+m2+m3)
    print("   hist1",h(d1)); print("   hist2",h(d2)); print("   hist3",[v for k,v in sorted(collections.Counter(d3[s] for s in ends2).items())])
    for name,pick in (("adversarial",max),("favourable",min)):
        c2={}
        for s in sorted(d2,key=d2.get):
            c2[s]=d3[s] if d2[s]==0 else pick(c2[t] for t in NB[s] if t in d2 and d2[t]==d2[s]-1)
        tot2={s:d2[s]+c2[s] for s in d2}
        c1={}
        for s in sorted(d1,key=d1.get):
            c1[s]=tot2[s] if d1[s]==0 else pick(c1[t] for t in NB[s] if d1[t]==d1[s]-1)
        tot={s:d1[s]+c1[s] for s in d1}
        w=max(tot.values())
        print("   %s ties: worst %d (attained by %d classes), mean %.2f; after first pond: worst %d"%(name,w,sum(v==w for v in tot.values()),sum(tot.values())/len(tot),max(tot2.values())))
run(0,'named',"B1 then named B2 (paper's Theorem)")
run(0,'adj',"B1 then nearer adjacent box")
