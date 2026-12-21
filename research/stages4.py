src=open('human4.py').read().split("def W(pick)")[0]
import io,contextlib
with contextlib.redirect_stdout(io.StringIO()): exec(src)
from collections import Counter,defaultdict
def cnt(col,b): return Counter(col[i] for i in range(16) if box[i]==b)
ADJP=[(0,1),(2,3),(0,2),(1,3)]
def feat1(s):
    col=s[1];C=[cnt(col,b) for b in range(4)]
    mx=max(max(c.values()) for c in C)
    tt=sum(1 for (x,y) in ADJP for c in range(4) if C[x][c]==2 and C[y][c]==2)
    return (mx,min(tt,3))
print("STAGE 1 (no pond finished): rows = (largest group of one colour in a pond, number of two-and-two splits between neighbouring ponds [3 = 3+]); columns = hops to first pond 1..4")
tab=defaultdict(Counter)
for s in d1:
    if d1[s]>0: tab[feat1(s)][d1[s]]+=1
for k in sorted(tab): print(k,[tab[k][d] for d in range(1,5)])
print()
print("STAGE 2 (exactly one pond finished, not trap): rows = (largest group in band-neighbour, in stack-neighbour, in diagonal pond) sorted for the two neighbours; columns = hops 1..5")
tab=defaultdict(Counter)
for s in d2:
    m=M[s]
    if len(m)!=1 or d2[s]==0: continue
    f=next(iter(m)); col=s[1]
    nb=[b for b in range(4) if b!=f and (b//2==f//2 or b%2==f%2)]; dg=[b for b in range(4) if b!=f and b not in nb][0]
    a=sorted(max(cnt(col,b).values()) for b in nb)
    tab[(a[0],a[1],max(cnt(col,dg).values()))][d2[s]]+=1
for k in sorted(tab): print(k,[tab[k][d] for d in range(1,6)])
print()
print("STAGE 3 (two adjacent ponds finished): rows = largest group in each unfinished pond; columns = hops 1..3")
tab=defaultdict(Counter)
for s in T2:
    if d3[s]==0: continue
    col=s[1];un=[b for b in range(4) if b not in M[s]]
    tab[tuple(sorted(max(cnt(col,b).values()) for b in un))][d3[s]]+=1
for k in sorted(tab): print(k,[tab[k][d] for d in range(1,4)])
