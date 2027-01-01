import itertools,collections
p=5
D=set(tuple(map(int,l.split()[1:])) for l in open('d5.txt'))
inv={1:1,2:3,3:2,4:4}
def norm(d):  # relabel symbols so f0=(1,0), first nonparallel=(0,1)
    v=[divmod(x,5) for x in d];a=v[0];b=next(w for w in v[1:5] if (a[0]*w[1]-a[1]*w[0])%5)
    D_=(a[0]*b[1]-a[1]*b[0])%5;i=inv[D_]
    # forms as rows: w = x a + y b
    return tuple((((w[0]*b[1]-w[1]*b[0])*i)%5)*5+((a[0]*w[1]-a[1]*w[0])*i)%5 for w in v)
def sc(x,c):
    a,b=divmod(x,5);return (a*c%5)*5+b*c%5
S=[[sc(x,c) for x in range(25)] for c in range(5)]
def images(d):
    f=d[:5];g=d[5:]
    yield norm(f[1:]+f[:1]+g)          # pi shift
    yield norm(f+g[1:]+g[:1])
    # lambda=2: rho(b)=2b, f->2f ; mu=2: pi(s)=2s, g->2g
    yield norm(tuple(S[2][x] for x in f)+tuple(g[(3*b)%5] for b in range(5)))
    yield norm(tuple(f[(3*s)%5] for s in range(5))+tuple(S[2][x] for x in g))
    yield norm(g+f)
seen=set();orb=[]
def typ(d):
    def t(h):
        q=sorted(collections.Counter(h).values(),reverse=True);return ''.join(map(str,q))
    return tuple(sorted((t(d[:5]),t(d[5:])),reverse=True))
bad=0
for d in D:
    if d in seen:continue
    st=[d];seen.add(d);n=0
    while st:
        x=st.pop();n+=1
        for y in images(x):
            if y not in D:bad+=1;continue
            if y not in seen:seen.add(y);st.append(y)
    orb.append((typ(d),n))
print('designs',len(D),'bad',bad,'classes',len(orb));print(sorted(collections.Counter(orb).items()))
