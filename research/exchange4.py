# What does a hop do, in frog terms?  4x4, lazy frogs (one component).
from itertools import combinations
from collections import Counter,deque
src=open('never_disturb4.py').read().split("def moves(g)")[0]
exec(src)   # grids, box, valid ...
def comps(g,a,b):
    cells=[i for i in range(16) if g[i] in(a,b)];seen=set();out=[]
    for s in cells:
        if s in seen: continue
        S={s};st=[s]
        while st:
            x=st.pop();r,c=divmod(x,4)
            for y in cells:
                if y not in S and g[y]!=g[x]:
                    r2,c2=divmod(y,4)
                    if r==r2 or c==c2 or box[x]==box[y]: S.add(y);st.append(y)
        seen|=S;out.append(frozenset(S))
    return out
def crossings(g,S,a,b,mode):
    """set of (number, from pond, to pond) for frogs that change pond"""
    key=(lambda i:i//4) if mode=='R' else (lambda i:i%4)
    res=set()
    for x in S:
        if g[x]==a:
            y=[z for z in S if g[z]==b and key(z)==key(x)][0]
            if box[x]!=box[y]: res.add((a,box[x],box[y]));res.add((b,box[y],box[x]))
    return res
def apply(g,S,a,b):
    h=list(g)
    for x in S:h[x]=a+b-g[x]
    return tuple(h)
ADJ=[(0,1,'R'),(2,3,'R'),(0,2,'C'),(1,3,'C')]
# Claim 1: a hop on {a,b} in Rows mode, for each band it touches, either moves nothing between the two ponds
#          or exchanges exactly the a-frog and b-frog of one pond with the a-frog and b-frog of the other.
ok=True;stat=Counter()
want={}
for g in grids:
    for a,b in combinations(range(4),2):
        for S in comps(g,a,b):
            for mode in 'RC':
                cr=crossings(g,S,a,b,mode)
                for (X,Y,m) in ADJ:
                    if m!=mode: continue
                    here={c for c in cr if {c[1],c[2]}=={X,Y}}
                    full={(a,X,Y),(b,X,Y),(a,Y,X),(b,Y,X)}
                    if here not in (set(),full): ok=False
                n=len(cr)//4
                stat[(len(S),mode,n)]+=1
print("Claim 1 (each pair of neighbouring ponds: nothing, or the a- and b-frogs are exchanged):",ok)
print("moves by (frogs in the component, mode, number of pond pairs that exchange):",sorted(stat.items()))
# For a wanted exchange (X,Y,{a,b}): is it available now, and is it clean (no other pond pair exchanges)?
def status(g,X,Y,m,a,b):
    for S in comps(g,a,b):
        cr=crossings(g,S,a,b,m)
        if (a,X,Y) in cr or (a,Y,X) in cr:
            return 'clean' if len(cr)==4 else 'double'
    return 'none'
tot=Counter()
for g in grids:
    for (X,Y,m) in ADJ:
        for a,b in combinations(range(4),2):
            tot[status(g,X,Y,m,a,b)]+=1
print("wanted exchange (pond pair, two numbers) over all grids:",dict(tot))
# set-up: fewest in-pond moves (any trade, done in Boxes mode: frogs stay in their ponds) until the exchange is clean
nb={g:set(apply(g,S,a,b) for a,b in combinations(range(4),2) for S in comps(g,a,b)) for g in grids}
setup=Counter()
for g in grids:
    for (X,Y,m) in ADJ:
        for a,b in combinations(range(4),2):
            if status(g,X,Y,m,a,b)=='clean': setup[0]+=1;continue
            d={g:0};q=deque([g]);found=None
            while q and found is None:
                u=q.popleft()
                for v in nb[u]:
                    if v not in d:
                        d[v]=d[u]+1
                        if status(v,X,Y,m,a,b)=='clean': found=d[v];break
                        q.append(v)
            setup[found]+=1
print("in-pond set-up moves needed before a clean exchange:",sorted(setup.items(),key=lambda kv:(kv[0] is None,kv[0])))
