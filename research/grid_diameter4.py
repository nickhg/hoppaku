from itertools import permutations,combinations
from collections import deque
def valid(g):
    for i in range(4):
        if len(set(g[4*i:4*i+4]))<4 or len({g[4*r+i] for r in range(4)})<4: return False
    for b in range(4):
        if len({g[4*(2*(b//2)+i)+2*(b%2)+j] for i in range(2) for j in range(2)})<4: return False
    return True
grids=set()
def rec(g):
    if len(g)==16:
        if valid(g): grids.add(tuple(g))
        return
    for v in range(4):
        i=len(g);r,c=divmod(i,4)
        if any(g[4*r+k]==v for k in range(c)) or any(g[4*k+c]==v for k in range(r)): continue
        rec(g+[v])
rec([])
def nb(g):
    out=set()
    for a,b in combinations(range(4),2):
        cells=[i for i in range(16) if g[i] in(a,b)];seen=set()
        for s in cells:
            if s in seen: continue
            S={s};st=[s]
            while st:
                x=st.pop();r,c=divmod(x,4)
                for y in cells:
                    if y not in S and g[y]!=g[x]:
                        r2,c2=divmod(y,4)
                        if r==r2 or c==c2 or (r//2==r2//2 and c//2==c2//2): S.add(y);st.append(y)
            seen|=S
            h=list(g)
            for x in S: h[x]=a+b-g[x]
            out.add(tuple(h))
    return out
print(len(grids))
N={g:nb(g) for g in grids}
ecc=[]
for s in grids:
    d={s:0};q=deque([s])
    while q:
        x=q.popleft()
        for y in N[x]:
            if y not in d:d[y]=d[x]+1;q.append(y)
    assert len(d)==288; ecc.append(max(d.values()))
print("diameter",max(ecc),"min ecc",min(ecc))
