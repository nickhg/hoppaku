#!/usr/bin/env python3
"""Number of normalized grids of the all-even extreme 9x9 profile, two ways.
(a) functions: sum over (f1,f2) of |{g orthogonal to x, f1, f2}|^2, with 216 choices for each map;
(b) fiber partitions: 36 partitions on each side, c(P,Q) = number of band partitions orthogonal to P and Q,
    count = 6^4 * sum c(P,Q)^2.   Both must give 15,966,720."""
from itertools import product
from collections import Counter
X=[i//3 for i in range(9)];Y=[i%3 for i in range(9)]
orth=lambda f,g: len(set(zip(f,g)))==9
allf=list(product(range(3),repeat=9))
F=[f for f in allf if orth(f,Y)];G=[g for g in allf if orth(X,g)]
assert len(F)==len(G)==216
# (a)
A=[frozenset(j for j,g in enumerate(G) if orth(f,g)) for f in F]
a=sum(len(A[i]&A[j])**2 for i in range(216) for j in range(216))
# (b)
part=lambda f: frozenset(frozenset(i for i in range(9) if f[i]==v) for v in range(3))
porth=lambda P,Q: all(len(p&q)==1 for p in P for q in Q)
PF=sorted({part(f) for f in F},key=lambda P:sorted(map(sorted,P)));PG=sorted({part(g) for g in G},key=lambda P:sorted(map(sorted,P)))
assert len(PF)==len(PG)==36
C=[frozenset(j for j,R in enumerate(PG) if porth(P,R)) for P in PF]
hist=Counter(len(C[i]&C[j]) for i in range(36) for j in range(36))
b=6**4*sum(n*c*c for c,n in hist.items())
print("functions:",a,"| partitions:",b,"| c(P,Q) histogram:",sorted(hist.items()),"| sum of squares",sum(n*c*c for c,n in hist.items()))
assert a==b==15966720
