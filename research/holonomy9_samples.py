import sys,random
sys.argv=[sys.argv[0],"0"]
src=open('holonomy9.py').read().split("A=[[0]*9")[0]
exec(src)
def profile(s):
    G=[[int(ch)-1 for ch in s[r*9:r*9+9]] for r in range(9)];prof=[]
    def par(p): return sum(p[i]>p[j] for i in range(3) for j in range(i+1,3))%2
    for st in range(3):
        e=0
        for d in range(9):
            p=[0]*3
            for r in range(9):
                for c in range(3*st,3*st+3):
                    if G[r][c]==d:p[r//3]=c%3
            e+=1-par(p)
        prof.append(e//3)
    for b in range(3):
        e=0
        for d in range(9):
            p=[0]*3
            for r in range(3*b,3*b+3):
                for c in range(9):
                    if G[r][c]==d:p[c//3]=r%3
            e+=1-par(p)
        prof.append(e//3)
    return tuple(prof)
def rnd(rng):
    g=[-1]*81
    def rec(i):
        if i==81:return True
        vs=list(range(9));rng.shuffle(vs)
        for v in vs:
            r,c=divmod(i,9)
            if any(g[r*9+k]==v for k in range(c)) or any(g[k*9+c]==v for k in range(r)) or any(g[j]==v for j in range(i) if BOX[j]==BOX[i]):continue
            g[i]=v
            if rec(i+1):return True
        g[i]=-1;return False
    rec(0);return "".join(str(v+1) for v in g)
rng=random.Random(7)
for k in range(6):
    s=rnd(rng);run("random %s"%(profile(s),),s,4)
lines=[l.split() for l in open('frozen_mixed_239.txt')]
for l in lines[:8]:
    s=l[-1];run("isolated %s"%(profile(s),),s,3)
