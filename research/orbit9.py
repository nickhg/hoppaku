#!/usr/bin/env python3
"""Orbits of 9x9 grids under the 3,359,232 geometric symmetries, modulo symbol relabeling.
For each grid: canonical form (the smallest first-row-normalized image) and stabilizer order.
Then: number of distinct orbits, sizes, and the lower bound on labeled trade components.
Also checks, per grid, that it is trade-isolated, and that its profile has a grid with a proper trade
(second file: lines containing a profile '(a,b,c,d,e,f)' and an 81-digit grid).
usage: orbit9.py ISOLATED_FILE [...] --witnesses FILE     (needs NumPy)"""
import sys, re
from itertools import permutations, combinations
import numpy as np

def lineperms():
    out=[]
    for bp in permutations(range(3)):
        for a in permutations(range(3)):
            for b in permutations(range(3)):
                for c in permutations(range(3)):
                    w=(a,b,c); out.append([3*bp[k]+w[k][j] for k in range(3) for j in range(3)])
    return np.array(out)
L=lineperms()

def norm(A):
    m=A.shape[0]; lut=np.zeros((m,10),dtype=np.int8); lut[np.arange(m)[:,None],A[:,0,:]]=np.arange(1,10,dtype=np.int8)
    return lut[np.arange(m)[:,None,None],A].reshape(m,81)

def lexmin(A):
    idx=np.arange(len(A))
    for j in range(81):
        col=A[idx,j]; idx=idx[col==col.min()]
        if len(idx)==1: break
    return A[idx[0]]

def canon(s):
    g=np.array([int(c) for c in s],dtype=np.int8).reshape(9,9)
    base=norm(g[None])[0]; best=None; stab=0
    for T in (g,g.T):
        for rp in L:
            A=norm(np.ascontiguousarray(T[rp][:,L].transpose(1,0,2)))
            stab+=int((A==base).all(axis=1).sum())
            m=lexmin(A)
            if best is None or tuple(m)<tuple(best): best=m
    return ''.join(map(str,best)),stab

def sign3(p): return 1 if (p[0]-p[1])*(p[1]-p[2])*(p[0]-p[2])<0 else -1   # sign of a permutation of 0,1,2 given as a list

def profile(s):
    """six coordinates: for each stack, then each band, (number of symbols with an even box-to-line map)/3"""
    g=[int(c)-1 for c in s]; out=[]
    for axis in (0,1):
        for k in range(3):
            ev=0
            for d in range(9):
                p=[None]*3
                for i,x in enumerate(g):
                    r,c=divmod(i,9)
                    if x!=d: continue
                    if axis==0 and c//3==k: p[r//3]=c%3
                    if axis==1 and r//3==k: p[c//3]=r%3
                ev+=(sign3(p)==1)
            assert ev%3==0; out.append(ev//3)
    return tuple(out)

def pair_components(s):
    """sizes of the two-symbol trade components over all 36 pairs"""
    g=[int(c)-1 for c in s]; w={}
    for i,d in enumerate(g):
        r,c=divmod(i,9); w[(d,0,r)]=i; w[(d,1,c)]=i; w[(d,2,r//3*3+c//3)]=i
    key=lambda i:((0,i//9),(1,i%9),(2,(i//9)//3*3+(i%9)//3))
    sizes=[]
    for a,b in combinations(range(9),2):
        cells=[i for i,d in enumerate(g) if d in (a,b)]; seen=set()
        for st in cells:
            if st in seen: continue
            comp=[st]; seen.add(st)
            for i in comp:
                o=b if g[i]==a else a
                for k in key(i):
                    j=w[(o,)+k]
                    if j not in seen: seen.add(j); comp.append(j)
            sizes.append(len(comp))
    return sizes

if __name__=="__main__":
    args=sys.argv[1:]; wf=None
    if '--witnesses' in args: k=args.index('--witnesses'); wf=args[k+1]; args=args[:k]+args[k+2:]
    grids=[]
    for fn in args:
        for line in open(fn):
            t=re.findall(r'\b\d{81}\b',line)
            if t: grids.append(t[0])
    assert len(set(grids))==len(grids)
    wit={}
    if wf:
        for line in open(wf):
            t=re.findall(r'\b\d{81}\b',line)
            if t and min(pair_components(t[-1]))<18: wit[profile(t[-1])]=t[-1]
    orbits={}; stabs={}; profs=set(); N=3359232
    for n,s in enumerate(grids):
        assert set(pair_components(s))=={18},"not isolated"
        p=profile(s); profs.add(p)
        assert any(x in (1,2) for x in p),"extreme profile"
        if wf: assert p in wit,("no witness",p)
        c,st=canon(s); assert N%st==0
        orbits.setdefault(c,(N//st,[]))[1].append(n); stabs[st]=stabs.get(st,0)+1
        print(n+1,c[:27],st,file=sys.stderr,flush=True)
    tot=sum(v[0] for v in orbits.values())
    print("grids",len(grids),"| all isolated, all in non-extreme profiles | profiles",len(profs),"| each with a non-isolated witness:",bool(wf))
    print("distinct orbits",len(orbits)); print("stabilizer orders (order: grids)",sorted(stabs.items()))
    sz={}
    for v in orbits.values(): sz[v[0]]=sz.get(v[0],0)+1
    print("orbit sizes (size: orbits)",sorted(sz.items()))
    print("grids per orbit (count: orbits)",sorted({k:[len(v[1]) for v in orbits.values()].count(k) for k in {len(v[1]) for v in orbits.values()}}.items()))
    print("isolated grids in the union of the orbits:",tot)
    print("lower bound 1493056 + 4032 +",tot,"=",1493056+4032+tot)
    with open("orbit_reps.txt","w") as f:
        for c,v in sorted(orbits.items()): f.write("%s size %d found %d\n"%(c,v[0],len(v[1])))
