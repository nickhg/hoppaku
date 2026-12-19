import sys
from itertools import combinations
def check(s):
    G=[[int(ch)-1 for ch in s[r*9:r*9+9]] for r in range(9)]
    for i in range(9):
        assert len(set(G[i]))==9 and len({G[r][i] for r in range(9)})==9
    for b in range(3):
        for t in range(3):
            assert len({G[r][c] for r in range(3*b,3*b+3) for c in range(3*t,3*t+3)})==9
    def par(p): return sum(p[i]>p[j] for i in range(3) for j in range(i+1,3))%2
    prof=[]
    for st in range(3):
        e=0
        for d in range(9):
            p=[0]*3
            for r in range(9):
                for c in range(3*st,3*st+3):
                    if G[r][c]==d:p[r//3]=c%3
            e+=1-par(p)
        assert e%3==0; prof.append(e//3)
    for b in range(3):
        e=0
        for d in range(9):
            p=[0]*3
            for r in range(3*b,3*b+3):
                for c in range(9):
                    if G[r][c]==d:p[c//3]=r%3
            e+=1-par(p)
        assert e%3==0; prof.append(e//3)
    sizes=set()
    for a,b in combinations(range(9),2):
        cells=[(r,c) for r in range(9) for c in range(9) if G[r][c] in (a,b)]
        S={cells[0]};st=[cells[0]]
        while st:
            r,c=st.pop();o=b if G[r][c]==a else a
            for y in cells:
                if y not in S and G[y[0]][y[1]]==o and (y[0]==r or y[1]==c or (y[0]//3==r//3 and y[1]//3==c//3)):
                    S.add(y);st.append(y)
        sizes.add(len(S))
    return tuple(prof),sizes
profs=set();n=0
for line in open(sys.argv[1] if len(sys.argv)>1 else 'frozen_mixed_239.txt'):
    s=line.split()[-1]; p,sz=check(s); assert sz=={18},(s,sz); profs.add(p); n+=1
print(n,"grids verified: valid, every pair a single 18-cell component")
print(len(profs),"distinct profiles; extreme among them:",sum(all(k in(0,3) for k in p) for p in profs))
from collections import Counter
print("number of mixed coordinates per grid:",sorted(Counter(sum(k in(1,2) for k in eval(line.split('profile ')[1].split(' ')[0])) for line in open(sys.argv[1] if len(sys.argv)>1 else 'frozen_mixed_239.txt')).items()))
