# cc, 30 Dec 2026: which affine trade-isolated 9x9 grids are symbol-Hamiltonian? Tested on the grid itself.
import itertools
forms=[(a,b,c) for a in range(3) for b in range(3) for c in range(3) if (a,b)!=(0,0)]   # a*x+b*y+c
def ev(f,d):return (f[0]*d[0]+f[1]*d[1]+f[2])%3
def par(f,g):return (f[0]*g[1]-f[1]*g[0])%3==0
def direc(f):return min((f[0],f[1]),((2*f[0])%3,(2*f[1])%3))
syms=[(x,y) for x in range(3) for y in range(3)]
def grid(F,G):
    A=[[None]*9 for _ in range(9)]
    for b in range(3):
        for s in range(3):
            for i,d in enumerate(syms):
                r=3*b+(s+ev(G[b],d))%3;c=3*s+(b+ev(F[s],d))%3
                if A[r][c] is not None:return None
                A[r][c]=i
    return A
def one_cycle(A,a,d,box):
    cells=[(r,c) for r in range(9) for c in range(9) if A[r][c] in (a,d)];par_={x:x for x in cells}
    def f(x):
        while par_[x]!=x:par_[x]=par_[par_[x]];x=par_[x]
        return x
    for x in cells:
        for y in cells:
            if A[x[0]][x[1]]!=A[y[0]][y[1]] and (x[0]==y[0] or x[1]==y[1] or (box and x[0]//3==y[0]//3 and x[1]//3==y[1]//3)):par_[f(x)]=f(y)
    return len({f(x) for x in cells})==1
tot=iso=ham=rule=agree=0
for F in itertools.product(forms,repeat=3):
    if F[0]!=(1,0,0):continue                       # f0 = x
    ds={direc(f) for f in F}
    if len(ds)!=2:continue
    first=[f for f in F if not par(f,F[0])][0]
    if first!=(0,1,0):continue                      # first stack form not parallel to x is y
    for G in itertools.product(forms,repeat=3):
        dg={direc(g) for g in G}
        if len(dg)!=2 or dg&ds:continue
        A=grid(F,G);assert A is not None;tot+=1
        pairs=list(itertools.combinations(range(9),2))
        assert all(one_cycle(A,a,d,True) for a,d in pairs);iso+=1
        h=all(one_cycle(A,a,d,False) for a,d in pairs)
        def same(T):
            for i in range(3):
                for j in range(i):
                    if par(T[i],T[j]):return T[i][:2]==T[j][:2]
        r=same(F) and same(G)
        ham+=h;rule+=r;agree+=(h==r)
print('affine grids',tot,'isolated',iso,'symbol-Hamiltonian',ham,'rule says',rule,'agree',agree)
# the map T on boxes, case (ii): w_0=0, w_1,w_2 nonzero, all u_b nonzero
def cyc(u,w):
    seen=set();out=[]
    for st in itertools.product(range(3),repeat=2):
        if st in seen:continue
        n=0;x=st
        while x not in seen:
            seen.add(x);n+=1;b,s=x;s2=(s+u[b])%3;x=((b+w[s2])%3,s2)
        out.append(n)
    return tuple(sorted(out,reverse=True))
import collections
for z in range(3):
    eq=collections.Counter();ne=collections.Counter()
    for u in itertools.product((1,2),repeat=3):
        for w1 in (1,2):
            for w2 in (1,2):
                w=[0,0,0];w[(z+1)%3]=w1;w[(z+2)%3]=w2
                (eq if w1==w2 else ne)[cyc(u,w)]+=1
    print('zero at',z,'equal:',dict(eq),'opposite:',dict(ne))
