import random,sys,collections
from pynauty import Graph,autgrp
random.seed(5)
def dirn(w,p):
    if w[0]%p==0:return p
    return w[1]*pow(w[0],-1,p)%p
def L(p,f,g):
    N=p*p;S=[None]*(N*N)
    for b in range(p):
        for s in range(p):
            for x in range(p):
                for y in range(p):
                    r=p*b+(s+g[b][0]*x+g[b][1]*y)%p;c=p*s+(b+f[s][0]*x+f[s][1]*y)%p
                    assert S[r*N+c] is None;S[r*N+c]=x*p+y
    return S
def order(p,S):
    N=p*p;n=3*N+N*N
    adj={3*N+i:[i//N,N+i%N,2*N+S[i]] for i in range(N*N)}
    g=Graph(n,adjacency_dict=adj,vertex_coloring=[set(range(N)),set(range(N,2*N)),set(range(2*N,3*N)),set(range(3*N,n))])
    a=autgrp(g);return round(a[1]*10**a[2])
def ham(p,f,g):
    for x in range(p):
        for y in range(p):
            if x==y==0:continue
            b=s=n=0
            while True:
                s=(s+g[b][0]*x+g[b][1]*y)%p;b=(b-f[s][0]*x-f[s][1]*y)%p;n+=1
                if b==s==0:break
            if n!=p*p:return False
    return True
for p,T in ((3,200),(5,300),(7,40)):
    al=[(x,y) for x in range(p) for y in range(p) if x or y];res=collections.Counter();bad=0;h=0;t=0
    while t<T:
        # choose direction sets, small ones too, to favour symmetric designs
        k=random.randint(2,p-1);ds=random.sample(range(p+1),k);rest=[d for d in range(p+1) if d not in ds];l=random.randint(2,len(rest));es=random.sample(rest,l)
        F=[w for w in al if dirn(w,p) in ds];G=[w for w in al if dirn(w,p) in es]
        if random.random()<.5:F=random.sample(F,min(len(F),random.randint(2,3)));G=random.sample(G,min(len(G),random.randint(2,3)))
        f=[random.choice(F) for _ in range(p)];g=[random.choice(G) for _ in range(p)]
        if len({dirn(w,p) for w in f})<2 or len({dirn(w,p) for w in g})<2:continue
        t+=1;o=order(p,L(p,f,g));h+=ham(p,f,g);e=0;q=o
        while q%p==0:q//=p;e+=1
        res[o]+=1;bad+=e!=2
    print(f'p={p}: {t} trade-isolated affine grids ({h} symbol-Hamiltonian), p-part not p^2: {bad}; orders',dict(sorted(res.items())))
# control: forms all parallel on one side (hypothesis fails)
p=5;print('control, one stack direction only:',order(p,L(p,[(1,0)]*5,[(0,1),(1,1),(0,1),(1,1),(2,1)])))
