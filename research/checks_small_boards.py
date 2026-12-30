# independent checks, written from the paper's definitions only
import itertools as I, random, collections as Co
from sympy.combinatorics import Permutation as P, PermutationGroup as PG
def geom(p,q):
    N=p*q;R=[i//N for i in range(N*N)];C=[i%N for i in range(N*N)];B=[(i//N//p)*(N//q)+(i%N)//q for i in range(N*N)];return N,R,C,B
def comps(g,a,b,geo):
    N,R,C,B=geo;cells=[i for i in range(N*N) if g[i] in(a,b)];par={i:i for i in cells}
    def f(x):
        while par[x]!=x:x=par[x]
        return x
    for L in(R,C,B):
        d={}
        for i in cells:d.setdefault(L[i],[]).append(i)
        for x,y in d.values():par[f(x)]=f(y)
    o={}
    for i in cells:o.setdefault(f(i),[]).append(i)
    return list(o.values())
def boxperm(g,comp,a,L,geo):
    N,R,C,B=geo;pi=list(range(N));bc={L[i]:i for i in comp if g[i]!=a}
    for i in comp:
        if g[i]==a:pi[B[i]]=B[bc[L[i]]]
    return tuple(pi)
def trade(g,comp,a,b):
    h=list(g)
    for i in comp:h[i]=b if g[i]==a else a
    return tuple(h)
def norm(g,N):
    m={g[i]:i for i in range(N)};return tuple(m[x] for x in g)
def gens(g,geo):
    N,R,C,B=geo;S=set()
    for a,b in I.combinations(range(N),2):
        for c in comps(g,a,b,geo):
            for L in(R,C):S.add(boxperm(g,c,a,L,geo))
    S.discard(tuple(range(N)));return S
def order(S,N): return PG([P(list(s)) for s in S]).order() if S else 1
def allgrids(geo):
    N,R,C,B=geo;out=[];g=list(range(N))+[None]*(N*N-N)
    ru=[set() for _ in range(N)];cu=[{i} for i in range(N)];bu=[set() for _ in range(N)]
    for i in range(N):bu[B[i]].add(i)
    def rec(i):
        if i==N*N:out.append(tuple(g));return
        for d in range(N):
            if d in ru[R[i]] or d in cu[C[i]] or d in bu[B[i]]:continue
            g[i]=d;ru[R[i]].add(d);cu[C[i]].add(d);bu[B[i]].add(d);rec(i+1);ru[R[i]].discard(d);cu[C[i]].discard(d);bu[B[i]].discard(d)
    rec(N);return out
if __name__=='__main__':
    # numbers in Theorem 3
    for n,t,D in(('free',82944,[12,72,468,2236,9140,22376,27328,17472,3840]),('fixed',1990656,[12,144,1232,7976,38580,153256,383472,581568,510304,273856,40256]),
      ('pic1',47775744,[1,22,311,3780,36073,258928,1438987,5817958,12525872,15653248,9531124,2493648,15792]),('pic2',47775744,[1,20,318,3856,37501,282430,1590948,6168200,12901754,14743220,8884104,3151408,11984])):
        print(n,sum(D)==t,round(sum(i*x for i,x in enumerate(D))/t,3))
    g4=geom(2,2);G=tuple(int(x)-1 for x in'1234341221434321');print('4x4 example generates S4:',order(gens(G,g4),4)==24)
    # 6x6
    g6=geom(2,3);A=allgrids(g6);print('6x6 normalized grids',len(A));idx={g:i for i,g in enumerate(A)};par=list(range(len(A)))
    def f(x):
        while par[x]!=x:par[x]=par[par[x]];x=par[x]
        return x
    gs=[]
    for g in A:
        for a,b in I.combinations(range(6),2):
            for c in comps(g,a,b,g6):par[f(idx[g])]=f(idx[norm(trade(g,c,a,b),6)])
        gs.append(frozenset(gens(g,g6)))
    cs=Co.Counter(f(i) for i in range(len(A)));print('components',sorted(cs.values()))
    cache={};full=Co.Counter()
    for i,s in enumerate(gs):
        if s not in cache:cache[s]=order(s,6)==720
        full[f(i)]+=cache[s]
    print('grids whose own trades give S6, per component',sorted((cs[r],full[r]) for r in cs))
    # Remark 4
    g16=geom(4,4);g=tuple((4*r+r//4+c)%16 for r in range(16) for c in range(16))
    c=[c for c in comps(g,0,2,g16) if 0 in c][0];h=trade(g,c,0,2)
    pi=lambda g,d:tuple(next(i%16 for i in range(256) if g[i]==d and g16[3][i]==4*b) for b in range(4))
    print('Remark 4',pi(g,0),pi(g,2),'->',pi(h,0),pi(h,2),'multiset over all symbols changed:',Co.Counter(pi(g,d) for d in range(16))!=Co.Counter(pi(h,d) for d in range(16)))
