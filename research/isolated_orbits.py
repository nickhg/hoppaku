from checks_small_boards import *
import math
g9=geom(3,3);F3=range(3);even={p:P(list(p)).is_even for p in I.permutations(F3)}
S=[tuple(int(c)-1 for c in l.strip()) for l in open('iso_all.txt')]
canon=lambda c:frozenset(frozenset(i for i in range(81) if c[i]==d) for d in range(9))
idx={canon(g):i for i,g in enumerate(S)};T1=frozenset(i for i in range(81) if S[0][i]==0);assert all(T1 in k for k in idx)
rows={i//9:i%9 for i in T1}
def tomap(t): # the unique within-band row / within-stack column permutation taking template t to T1
    box=lambda i:(i//27,i%9//3);a={box(i):i for i in t};b={box(i):i for i in T1};r={};c={}
    for k in a:r[a[k]//9]=b[k]//9;c[a[k]%9]=b[k]%9
    return r,c
def app(part,f):return frozenset(frozenset(f(i) for i in t) for t in part)
geo=[]
for bp in I.permutations(F3):
    for sp in I.permutations(F3):
        for tr in(0,1):
            def f(i,bp=bp,sp=sp,tr=tr):
                r,c=i//9,i%9
                if tr:r,c=c,r
                return (bp[r//3]*3+r%3)*9+sp[c//3]*3+c%3
            r,c=tomap(frozenset(map(f,T1)));geo.append([r[f(i)//9]*9+c[f(i)%9] for i in range(81)])
gens_=[geo[k] for k in range(72)]
par=list(range(len(S)))
def fd(x):
    while par[x]!=x:par[x]=par[par[x]];x=par[x]
    return x
# a small generating set of the stabilizer: band/stack adjacent swaps + transpose
for k,i in idx.items():
    for t in k:
        r,c=tomap(t);m=app(k,lambda x:r[x//9]*9+c[x%9]);par[fd(i)]=fd(idx[m])
keys=list(idx)
for g in gens_:
    for k in keys:par[fd(idx[k])]=fd(idx[app(k,lambda x:g[x])])
cl=Co.defaultdict(list)
for i in range(len(S)):cl[fd(i)].append(i)
def prof(G):
    p={(G[i],i//27,i%9//3):(i//9%3,i%9%3) for i in range(81)}
    return tuple(sum(even[tuple(p[d,b,s][1] for b in F3)] for d in range(9))//3 for s in F3)+tuple(sum(even[tuple(p[d,b,s][0] for s in F3)] for d in range(9))//3 for b in F3)
def part_to_T1(G):
    k=canon(G);t=next(iter(k));r,c=tomap(t);return app(k,lambda x:r[x//9]*9+c[x%9])
R=__import__('os').environ.get('RESEARCH','research/');import re
known={fd(idx[part_to_T1([int(c)-1 for c in m])]) for f in('frozen_mixed_239.txt','hits9.txt') for m in re.findall(r'\d{81}',open(R+f).read())}
print('orbits',len(cl),'| the 248 known grids hit',len(known))
tab=Co.Counter();tot=Co.Counter();st=Co.Counter();K=Co.Counter();out=[]
for r,v in cl.items():
    G=S[r];p=prof(G);a=sum(x in(1,2) for x in p[:3]);b=sum(x in(1,2) for x in p[3:]);n=len(v)*46656//9;assert len(v)*46656%9==0 and 3359232%n==0
    assert all(len(comps(G,x,y,g9))==1 for x,y in I.combinations(range(9),2))
    o=order(gens(G,g9),9);m=a+b;tab[m]+=1;tot[m]+=n;st[3359232//n]+=1;K[m>0,o]+=1
    out.append((m,tuple(sorted((a,b))),n,o,r in known,''.join(str(x+1) for x in norm(G,9))))
print('orbits by number of mixed coordinates',sorted(tab.items()));print('grids by number of mixed coordinates',sorted(tot.items()),sum(tot.values()))
print('stabilizer orders',sorted(st.items()));print('(mixed?, box-group order): orbits',dict(K));print('new mixed orbits',sum(1 for o in out if o[0] and not o[4]))
E0=tot[0];mx=sum(tot.values())-E0;print('extreme isolated',E0,64*23328,'mixed isolated',mx,'bound',1493056+4032+mx)
F={'RV':'123456789456789123789231564234178956695342817817695342368527491572914638941863275','SFB':'123456789456789123798231645275148936639527418814963257347892561561374892982615374','RW':'123456789456789132789231564235697418671842395948315627394178256567923841812564973','FE6a':'123456789457289163698713254261847935579362841834591627315928476786134592942675318'}
for n,g in F.items():
    G=[int(c)-1 for c in g];k=part_to_T1(G);print(n,'isolated',k in idx,'profile',prof(G),'known before',k in idx and fd(idx[k]) in known)
out.sort();open('isolated_orbits_127.txt','w').write('# one representative (first row 123456789) of each symmetry orbit of trade-isolated 9x9 grids\n# mixed_coordinates  mixed(stacks,bands sorted)  orbit_size  box_group_order  already_among_the_248_known  grid\n'+''.join(f'{m} {a[0]},{a[1]} {n} {o} {"yes" if k else "no"} {g}\n' for m,a,n,o,k,g in out))
