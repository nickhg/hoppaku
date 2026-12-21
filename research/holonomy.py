import sys,random,time,math
from itertools import combinations,permutations
from collections import deque
from sympy.combinatorics import Permutation,PermutationGroup
P,Q=int(sys.argv[1]),int(sys.argv[2])   # box height P, width Q
ONLY=sys.argv[3] if len(sys.argv)>3 else None
N=P*Q; BPB=N//Q   # boxes per band
BOX=[(i//N//P)*BPB+(i%N)//Q for i in range(N*N)]
def enum():
    out=[];g=list(range(N))+[-1]*(N*N-N)
    rows=[set() for _ in range(N)];cols=[set() for _ in range(N)];bxs=[set() for _ in range(N)]
    for i in range(N): rows[0].add(i);cols[i].add(i);bxs[BOX[i]].add(i)
    def rec(i):
        if i==N*N: out.append(tuple(g));return
        r,c=divmod(i,N);b=BOX[i]
        for v in range(N):
            if v in rows[r] or v in cols[c] or v in bxs[b]: continue
            g[i]=v;rows[r].add(v);cols[c].add(v);bxs[b].add(v);rec(i+1);rows[r].discard(v);cols[c].discard(v);bxs[b].discard(v)
        g[i]=-1
    rec(N);return out
def moves(g):
    res=[];pos=[[] for _ in range(N)]
    for i,v in enumerate(g): pos[v].append(i)
    for a,b in combinations(range(N),2):
        cells=pos[a]+pos[b];seen=set()
        for s in pos[a]:
            if s in seen: continue
            S={s};st=[s]
            while st:
                x=st.pop()
                for y in cells:
                    if y not in S and g[y]!=g[x] and (y//N==x//N or y%N==x%N or BOX[y]==BOX[x]): S.add(y);st.append(y)
            seen|=S
            h=list(g)
            for x in S:h[x]=a+b-g[x]
            rel=[0]*N
            for i in range(N): rel[h[i]]=i
            hn=tuple(rel[v] for v in h)
            for mode in range(3):
                key=(lambda i:i//N) if mode==0 else (lambda i:i%N) if mode==1 else (lambda i:BOX[i])
                m=[rel[d]*N+X for d in range(N) for X in range(N)]
                for x in S:
                    if g[x]==a:
                        y=[z for z in S if g[z]==b and key(z)==key(x)][0]
                        m[a*N+BOX[x]]=rel[a]*N+BOX[y]
                        m[b*N+BOX[y]]=rel[b]*N+BOX[x]
                res.append((hn,tuple(m)))
    return res
def profile(g):
    ks=[]
    for st in range(N//Q):
        ev=0
        for d in range(N):
            p=[0]*3
            for r in range(N):
                for c in range(st*Q,st*Q+Q):
                    if g[r*N+c]==d: p[r//P]=c%Q
            ev+=(sum(p[i]>p[j] for i in range(3) for j in range(i+1,3))%2==0)
        ks.append(ev//3)
    return tuple(ks)
t0=time.time()
G=enum();print("normalised grids",len(G),"%.0fs"%(time.time()-t0),flush=True)
done=set();ID=tuple(range(N*N));seenprof=set()
for g0 in G:
    if g0 in done: continue
    prof=profile(g0) if (Q==3 and P==2) else None
    if ONLY and str(prof)!=ONLY: continue
    T={g0:ID};q=deque([g0]);gens=set()
    while q:
        g=q.popleft();Tg=T[g]
        for h,m in moves(g):
            comp=tuple(m[Tg[i]] for i in range(N*N))
            if h not in T: T[h]=comp;q.append(h)
            else:
                Th=T[h];inv=[0]*(N*N)
                for i,v in enumerate(Th):inv[v]=i
                L=tuple(inv[comp[i]] for i in range(N*N))
                if L!=ID: gens.add(L)
    done|=set(T)
    print("component grids",len(T),"profile",prof,"distinct loop generators",len(gens),"%.0fs"%(time.time()-t0),flush=True)
    gl=sorted(gens);random.seed(1);random.shuffle(gl)
    cur=[Permutation(list(x)) for x in gl[:30]]
    while True:
        K=PermutationGroup(cur);o=K.order()
        miss=[x for x in gl if not K.contains(Permutation(list(x)))]
        print("  |K| so far",o,"generators outside:",len(miss),"%.0fs"%(time.time()-t0),flush=True)
        if not miss: break
        cur=cur+[Permutation(list(x)) for x in miss[:20]]
    Hord=o//math.factorial(N)
    dcount=sum(K.contains(Permutation([d*N+rho[X] for d in range(N) for X in range(N)])) for rho in permutations(range(N)))
    print("RESULT profile",prof,"grids",len(T),"|H|",Hord,"= N!^N /",math.factorial(N)**N//Hord if math.factorial(N)**N%Hord==0 else "?","|D∩H|",dcount,
          "solvable classes",len(T)*Hord//dcount,"%.0fs"%(time.time()-t0),flush=True)
