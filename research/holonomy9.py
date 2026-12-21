import sys,random,time,math
from itertools import combinations
from collections import deque
from sympy.combinatorics import Permutation,PermutationGroup
N=9;BOX=[(i//9//3)*3+(i%9)//3 for i in range(81)]
def norm(h):
    rel=[0]*N
    for i in range(N): rel[h[i]]=i
    return tuple(rel[v] for v in h),rel
def moves(g):
    res=[];pos=[[] for _ in range(N)]
    for i,v in enumerate(g): pos[v].append(i)
    for a,b in combinations(range(N),2):
        cells=pos[a]+pos[b];seen=set()
        for s in pos[a]:
            if s in seen: continue
            S={s};st=[s]
            while st:
                x=st.pop()
                for y in cells:
                    if y not in S and g[y]!=g[x] and (y//N==x//N or y%N==x%N or BOX[y]==BOX[x]): S.add(y);st.append(y)
            seen|=S
            h=list(g)
            for x in S:h[x]=a+b-g[x]
            hn,rel=norm(h)
            for mode in range(3):
                key=(lambda i:i//N) if mode==0 else (lambda i:i%N) if mode==1 else (lambda i:BOX[i])
                m=[rel[d]*N+X for d in range(N) for X in range(N)]
                for x in S:
                    if g[x]==a:
                        y=[z for z in S if g[z]==b and key(z)==key(x)][0]
                        m[a*N+BOX[x]]=rel[a]*N+BOX[y]
                        m[b*N+BOX[y]]=rel[b]*N+BOX[x]
                res.append((hn,tuple(m),len(S)))
    return res
def run(name,s,cap):
    t0=time.time()
    g0,_=norm([int(ch)-1 for ch in s]);ID=tuple(range(81))
    T={g0:ID};q=deque([g0]);gens=set();expanded=0
    while q and expanded<cap:
        g=q.popleft();Tg=T[g];expanded+=1
        for h,m,sz in moves(g):
            comp=tuple(m[Tg[i]] for i in range(81))
            if h not in T:
                T[h]=comp;q.append(h)
            else:
                Th=T[h];inv=[0]*81
                for i,v in enumerate(Th):inv[v]=i
                L=tuple(inv[comp[i]] for i in range(81))
                if L!=ID: gens.add(L)
    gl=sorted(gens);random.seed(1);random.shuffle(gl)
    cur=[Permutation(list(x)) for x in gl[:12]]
    full=math.factorial(9)**9//2*math.factorial(9)
    while True:
        K=PermutationGroup(cur);o=K.order()
        if o==full: break
        miss=[x for x in gl if not K.contains(Permutation(list(x)))]
        if not miss: break
        cur=cur+[Permutation(list(x)) for x in miss[:6]]
    H=o//math.factorial(9) if o%math.factorial(9)==0 else None
    print(name,"| grids seen",len(T),"expanded",expanded,"component exhausted" if not q else "ball only","| loop gens",len(gl),
          "| |K| =",o,"| full index-2?",o==full,"| index of H in S9^9:",(math.factorial(9)**9*math.factorial(9))/o,"| %.0fs"%(time.time()-t0),flush=True)
A=[[0]*9 for _ in range(9)]
def affine(f,g):
    G=[[0]*9 for _ in range(9)]
    for x in range(3):
        for y in range(3):
            d=3*x+y
            for b in range(3):
                for s in range(3):
                    G[3*b+(s+g[b](x,y))%3][3*s+(b+f[s](x,y))%3]=d
    return "".join(str(G[r][c]+1) for r in range(9) for c in range(9))
X=lambda x,y:x;Y=lambda x,y:y
gridA=affine([X,Y,X],[lambda x,y:x+y,lambda x,y:x-y,lambda x,y:x+y])
gridB=affine([X,X,X],[Y,Y,Y])
tests=[("Grid A (isolated affine)",gridA,5),("Grid B (extreme, giant comp)",gridB,int(sys.argv[1])),
       ("mixed isolated (3,3,0,1,1,0)","123456789956178423478923615815347296397612854642895137584731962731269548269584371",5),
       ("Platinum trellis (mixed)","123456789457189326689327154231645897745891632896732541318264975574918263962573418",int(sys.argv[1]))]
for n,s,c in tests: run(n,s,c)
