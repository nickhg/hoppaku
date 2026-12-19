# Independent check of handoff 42 section 1 over ALL first-row-normalised 6x6 grids (2x3 boxes).
import itertools, collections
N=6
def box(r,c): return (r//2)*2+c//3     # 3 bands x 2 stacks
grids=[]
def gen(g,pos,rm,cm,bm):
    if pos==36: grids.append(tuple(g)); return
    r,c=divmod(pos,6); b=box(r,c)
    for v in range(6):
        m=1<<v
        if rm[r]&m or cm[c]&m or bm[b]&m: continue
        g[pos]=v; rm[r]|=m; cm[c]|=m; bm[b]|=m
        gen(g,pos+1,rm,cm,bm)
        rm[r]^=m; cm[c]^=m; bm[b]^=m
g=[0]*36; rm=[0]*6; cm=[0]*6; bm=[0]*6
for c in range(6): g[c]=c; rm[0]|=1<<c; cm[c]|=1<<c; bm[box(0,c)]|=1<<c
gen(g,6,rm,cm,bm)
print("normalised grids:",len(grids))
def par3(p): return ((p[0]>p[1])+(p[0]>p[2])+(p[1]>p[2]))&1
def stackpar(g,s):   # parity of each symbol's (band -> column-in-stack) permutation
    out=[]
    for d in range(6):
        p=[0]*3
        for i,v in enumerate(g):
            r,c=divmod(i,6)
            if v==d and c//3==s: p[r//2]=c%3
        out.append(par3(p))
    return out
def cyc(pi):
    seen=set(); t=[]
    for x in pi:
        if x in seen or pi[x]==x: continue
        n=0; y=x
        while y not in seen: seen.add(y); y=pi[y]; n+=1
        t.append(n)
    return tuple(sorted(t))
types=collections.Counter(); rows_bad=0
colcyc=collections.defaultdict(collections.Counter)   # (#extreme stacks) -> cycle types
viol_ext=0; transp_generic=0; opp_par_not_transp=0
maxmoves=collections.defaultdict(int)
for g in grids:
    sp=[stackpar(g,0),stackpar(g,1)]
    ext=[len(set(x))==1 for x in sp]; ne=sum(ext); types[ne]+=1
    nm=0
    for a,b in itertools.combinations(range(6),2):
        cells=[i for i in range(36) if g[i] in (a,b)]
        def mate(i,kind):
            r,c=divmod(i,6)
            for j in cells:
                if g[j]!=g[i]:
                    r2,c2=divmod(j,6)
                    if (kind==0 and r==r2) or (kind==1 and c==c2) or (kind==2 and box(r,c)==box(r2,c2)): return j
        seen=set()
        for s in cells:
            if s in seen: continue
            comp={s}; st=[s]
            while st:
                x=st.pop()
                for k in range(3):
                    y=mate(x,k)
                    if y not in comp: comp.add(y); st.append(y)
            seen|=comp; nm+=3
            for kind in (0,1):
                pi={box(*divmod(i,6)):box(*divmod(mate(i,kind),6)) for i in comp if g[i]==a}
                if kind==0:
                    for X,Y in pi.items():
                        if not (Y==X or Y==X^1): rows_bad+=1      # band partner = same band, other stack
                        if Y!=X and pi.get(Y)!=X: rows_bad+=1
                else:
                    for X,Y in pi.items(): assert X%2==Y%2      # stays in its stack
                    colcyc[ne][cyc(pi)]+=1
                    for s2 in (0,1):
                        sub={X:Y for X,Y in pi.items() if X%2==s2}
                        ct=cyc(sub)
                        if ext[s2] and ct not in ((),(3,)): viol_ext+=1
                        if not ext[s2]:
                            if ct==(2,): transp_generic+=1
                            # full component in this stack with opposite parities => transposition?
    maxmoves[ne]=max(maxmoves[ne],nm)
print("grids by number of extreme stacks:",dict(types))
print("Rows-mode moves that are NOT products of band swaps:",rows_bad)
print("Columns-mode crossings in an extreme stack that are not trivial/3-cycle:",viol_ext)
print("transpositions seen in non-extreme stacks:",transp_generic)
for ne in sorted(colcyc): print("extreme stacks =",ne," column cycle types:",dict(colcyc[ne])," max moves/grid:",maxmoves[ne])
