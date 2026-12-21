"""Small independent check of the 3x3 contingency-matrix lemma.
No external dependencies. The proof in the accompanying note is analytic.
"""
from itertools import permutations, product
from collections import Counter

P=list(permutations(range(3)))
def canonical(M):
    return min(tuple(M[i][j] for i in p for j in q) for p in P for q in P)
types=set()
for p,q,r in product(P,repeat=3):
    M=[[0]*3 for _ in range(3)]
    for t in (p,q,r):
        for i,j in enumerate(t):
            M[i][j]+=1
    types.add(canonical(M))
assert len(types)==5

def forced_pairs(M):
    edges=[(i,j,k) for i in range(3) for j in range(3) for k in range(M[i][j])]
    matchings=[]
    for e0,e1,e2 in product(*[[e for e in edges if e[0]==i] for i in range(3)]):
        if len({e0[1],e1[1],e2[1]})==3:
            matchings.append({e0,e1,e2})
    return [(e,f) for i,e in enumerate(edges) for f in edges[i+1:]
            if all((e in m)==(f in m) for m in matchings)]

for m in sorted(types):
    M=[m[i:i+3] for i in (0,3,6)]
    result=forced_pairs(M)
    exceptional=sorted(m) in [[0]*6+[3]*3,[1]*9]
    assert bool(result)==(not exceptional)
    print(M, "forced symbol pairs", result)
print("All 5 types checked; 3 nonparallel, nonorthogonal types force pairs.")
