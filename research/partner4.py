# Partner numbers: what the two numbers of a trade look like inside the pond, and what "simple" help would cost.
from itertools import combinations
from collections import Counter,deque
src=open('exchange4.py').read().split("# Claim 1")[0]
exec(src)
def rel(g,X,a,b):
    pa=[i for i in range(16) if box[i]==X and g[i]==a][0];pb=[i for i in range(16) if box[i]==X and g[i]==b][0]
    return 'same row' if pa//4==pb//4 else 'same column' if pa%4==pb%4 else 'diagonal'
tab=Counter()
for g in grids:
    for (X,Y,m) in ADJ:
        for a,b in combinations(range(4),2):
            st=None;size=None
            for S in comps(g,a,b):
                cr=crossings(g,S,a,b,m)
                if (a,X,Y) in cr or (a,Y,X) in cr: st='clean' if len(cr)==4 else 'double';size=len(S)
            tab[('Rows (left-right)' if m=='R' else 'Columns (top-bottom)',rel(g,X,a,b),rel(g,Y,a,b),st,size)]+=1
for k in sorted(tab,key=str): print(k,tab[k])
