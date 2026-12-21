"""Constructive normal-form proof for non-isolated extreme 9x9 grids.
The mathematical proof uses only the three nonparallel, nonorthogonal
contingency-matrix types. This regression check independently validates every
local switch by reconstructing the actual grid and checking matching closure.
"""
from itertools import permutations, product
from random import Random
from collections import Counter
P=list(permutations(range(3)))
D=list(product(range(3),repeat=2))
X=tuple(x for x,y in D);Y=tuple(y for x,y in D)
TEMPLATES=[
    (((3,0,0),(0,2,1),(0,1,2)),((1,2),(2,1))),
    (((0,1,2),(1,1,1),(2,1,0)),((0,1),(1,2))),
    (((0,1,2),(1,2,0),(2,0,1)),((0,1),(1,0))),
]
def orth(a,b):return len(set(zip(a,b)))==9
def grid(f,g):
    A=[-1]*81
    for b,s in D:
        for d in range(9):
            r=(s+g[b][d])%3;c=(b+f[s][d])%3
            i=(3*b+r)*9+3*s+c
            assert A[i]==-1;A[i]=d
    return A
def valid(A):
    U=set(range(9))
    assert all(set(A[r*9:r*9+9])==U for r in range(9))
    assert all(set(A[c::9])==U for c in range(9))
    for b,s in D:
        assert {A[(3*b+r)*9+3*s+c] for r,c in D}==U
def parallel(a,b):return len(set(zip(a,b)))==3
def injective(ff):return len(set(zip(*ff)))==9
def swap(f,g,axis,j,a,b):
    """Check that the table swap is an actual elementary trade on a grid."""
    old=grid(f,g)
    if axis=='f':
        assert all(h[a]==h[b] for h in g)
        assert f[j][a]!=f[j][b]
        ff=f[j];newf=list(f);newg=list(g)
        affected={i for i,d in enumerate(old) if d in (a,b) and i%9//3==j}
        target=newf
    else:
        assert all(h[a]==h[b] for h in f)
        assert g[j][a]!=g[j][b]
        ff=g[j];newf=list(f);newg=list(g)
        affected={i for i,d in enumerate(old) if d in (a,b) and i//27==j}
        target=newg
    t=list(ff);t[a],t[b]=t[b],t[a];target[j]=tuple(t)
    assert len(affected)==6
    # Construct the matching graph in the 18 cells for this pair.
    def units(i):return (i//9,i%9,(i//9//3)*3+i%9//3)
    seen={next(iter(affected))};queue=list(seen)
    for i in queue:
        for k,d in enumerate(old):
            if d==a+b-old[i] and any(x==y for x,y in zip(units(i),units(k))):
                if k not in seen:seen.add(k);queue.append(k)
    assert seen==affected
    new=grid(newf,newg)
    assert new==[a+b-d if i in affected else d for i,d in enumerate(old)]
    valid(new)
    return newf,newg
def pair_from_bad_matrix(u,v):
    M=[[sum(x==i and y==j for x,y in zip(u,v)) for j in range(3)] for i in range(3)]
    for rows,cols in product(P,repeat=2):
        cur=tuple(tuple(M[i][j] for j in cols) for i in rows)
        for template,positions in TEMPLATES:
            if cur==template:
                z=[]
                for i,j in positions:
                    matches=[d for d in range(9) if u[d]==rows[i] and v[d]==cols[j]]
                    assert len(matches)==1
                    z+=matches
                return z
    raise AssertionError(M)
def normalize(f,g):
    initial=grid(f,g);valid(initial)
    if injective(f) and injective(g):return None
    rev=injective(f)
    if rev:f,g=g,f
    # In the reflected case, the same algorithm is performed with the
    # axes interchanged. The table representation is valid for either axis.
    steps=[];f=list(f);g=list(g)
    for j in (1,2):
        assert not orth(f[0],f[j])
        count=0
        while not parallel(f[0],f[j]):
            a,b=pair_from_bad_matrix(f[0],f[j])
            f,g=swap(f,g,'f',j,a,b);steps.append(('f',j,a,b));count+=1
            assert count<=2
    assert all(parallel(f[0],h) for h in f)
    for j in (1,2):
        for a in range(9):
            if g[j][a]!=g[0][a]:
                b=next(d for d in range(9) if f[0][d]==f[0][a] and g[j][d]==g[0][a])
                f,g=swap(f,g,'g',j,a,b);steps.append(('g',j,a,b))
    assert g[0]==g[1]==g[2]
    for j in (1,2):
        for a in range(9):
            if f[j][a]!=f[0][a]:
                b=next(d for d in range(9) if g[0][d]==g[0][a] and f[j][d]==f[0][a])
                f,g=swap(f,g,'f',j,a,b);steps.append(('f',j,a,b))
    assert f[0]==f[1]==f[2] and g[0]==g[1]==g[2]
    assert len(steps)<=28
    return len(steps)
if __name__=='__main__':
    rng=Random(72126)
    fs=[tuple(ps[y][x] for x,y in D) for ps in product(P,repeat=3)]
    gs=[tuple(ps[x][y] for x,y in D) for ps in product(P,repeat=3)]
    compat={f:set(g for g in gs if orth(f,g)) for f in fs}
    counts=Counter();maxsteps=0
    for _ in range(5000):
        f1,f2=rng.choices(fs,k=2)
        gchoices=sorted(compat[f1]&compat[f2])
        g1,g2=rng.choices(gchoices,k=2)
        d=normalize([X,f1,f2],[Y,g1,g2])
        counts[d]+=1
        if d is not None:maxsteps=max(maxsteps,d)
    print('Trial count:',sum(counts.values()))
    print('Isolated trials skipped:',counts.pop(None,0))
    print('Non-isolated grids normalized:',sum(counts.values()))
    print('Trade counts:',sorted(counts.items()))
    print('Maximum observed:',maxsteps)
    print('Every table switch verified as a six-cell elementary trade.')
