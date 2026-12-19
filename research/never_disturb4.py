from itertools import permutations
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
box=[2*(i//4//2)+(i%4)//2 for i in range(16)]
def moves(g):
    out=[]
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
                        if r==r2 or c==c2 or box[x]==box[y]: S.add(y);st.append(y)
            seen|=S
            h=list(g)
            for x in S: h[x]=a+b-g[x]
            for key in (lambda i:i//4, lambda i:i%4, lambda i:box[i]):
                pairs=[]
                for x in S:
                    if g[x]==a:
                        y=[z for z in S if g[z]==b and key(z)==key(x)][0]; pairs.append((x,y))
                out.append((tuple(h),tuple(pairs)))
    return out
MV={g:moves(g) for g in grids}
def run(done):  # done = list of boxes fixed with colours = box index
    start=[]
    for g in grids:
        for p in permutations(range(4)):
            if all(p[b]==b for b in done): start.append((g,tuple(p[box[i]] for i in range(16))))
    d={s:0 for s in start};q=deque(start)
    while q:
        g,col=q.popleft()
        for h,pairs in MV[g]:
            c=list(col)
            for x,y in pairs:c[x],c[y]=c[y],c[x]
            if any(c[i]!=b for b in done for i in range(16) if box[i]==b): continue
            t=(h,tuple(c))
            if t not in d:d[t]=d[(g,col)]+1;q.append(t)
    from collections import Counter
    return len(d),sorted(Counter(d.values()).items())
for done in ([0],[0,1],[0,3],[0,1,2]):
    n,dist=run(done); print(done,n,dist)
print("--- stage 2: pond 0 done, distance to pond 0 + an adjacent pond (1 or 2) done, pond 0 never disturbed")
def mono(col,b):
    s={col[i] for i in range(16) if box[i]==b}; return len(s)==1
# all solvable states with box0 done = reached set of run([0]); recompute set
start=[]
for g in grids:
    for p in permutations(range(4)):
        if p[0]==0: start.append((g,tuple(p[box[i]] for i in range(16))))
allst={s for s in start};q=deque(start)
while q:
    g,col=q.popleft()
    for h,pairs in MV[g]:
        c=list(col)
        for x,y in pairs:c[x],c[y]=c[y],c[x]
        if any(c[i]!=0 for i in (0,1,4,5)): continue
        t=(h,tuple(c))
        if t not in allst:allst.add(t);q.append(t)
from collections import Counter
for label,targets in (("adjacent (1 or 2)",(1,2)),("pond 1 only",(1,)),("any incl diagonal",(1,2,3))):
    src=[s for s in allst if any(mono(s[1],b) for b in targets)]
    d={s:0 for s in src};q=deque(src)
    while q:
        g,col=q.popleft()
        for h,pairs in MV[g]:
            c=list(col)
            for x,y in pairs:c[x],c[y]=c[y],c[x]
            if any(c[i]!=0 for i in (0,1,4,5)): continue
            t=(h,tuple(c))
            if t not in d:d[t]=d[(g,col)]+1;q.append(t)
    print(label,len(d),sorted(Counter(d.values()).items()))
    if label.startswith("adj"):
        # at distance 1 states: check two-and-two shape: some adjacent pond has exactly 2 of a colour, and 2 more of that colour in the other pond of... 
        D=d
# characterise distance-1 and how many frogs of the completing colour the target pond holds at distance 2
def cnt(col,b):
    c=Counter(col[i] for i in range(16) if box[i]==b); return max(v for k,v in c.items())
for dist in (1,2,3,4):
    cc=Counter()
    for s,v in D.items():
        if v==dist: cc[(cnt(s[1],1),cnt(s[1],2))]+=1
    print("dist",dist,"(max same-colour in pond1, pond2):",sorted(cc.items()))
