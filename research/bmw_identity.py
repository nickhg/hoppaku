import sys
sys.argv=['bmw_sudoku.py',sys.argv[1]]
exec(open('bmw_sudoku.py').read().split('for al in range(1,p):')[0])
def affine(fs,gb):   # forms as (coef x, coef y, const); paper layout
    G=[[None]*N for _ in range(N)]
    for b in range(p):
        for s in range(p):
            for x in range(p):
                for y in range(p):
                    g=gb[b];f=fs[s]
                    G[b*p+(s+g[0]*x+g[1]*y+g[2])%p][s*p+(b+f[0]*x+f[1]*y+f[2])%p]=x*p+y
    return G
bad=0;tot=0
for al in range(1,p):
    for be in range(1,p):
        if al*be%p==1: continue
        G,ok=sudoku(L(al,be))
        fs=[(1,be,0)]+[(1,0,0)]*(p-1); gb=[(-al,-1,0)]+[(0,-1,0)]*(p-1)
        tot+=1; bad+= G!=affine(fs,gb)
print(f'p={p}: BMW squares equal to the affine grid with the stated forms: {tot-bad} of {tot}')
if p==5:
    def ham(G):
        rc=[{G[r][c]:c for c in range(N)} for r in range(N)]; cr=[{G[r][c]:r for r in range(N)} for c in range(N)]
        for a in range(N):
            for d in range(a):
                r=0;n=0
                while True:
                    r=cr[rc[r][d]][a];n+=1
                    if r==0:break
                if n!=N:return False
        return True
    import random;random.seed(1);found={2:0,3:0};tried=0
    forms=[(i,j,0) for i in range(p) for j in range(p) if (i,j)!=(0,0)]
    ind=lambda f,g:(f[0]*g[1]-f[1]*g[0])%p!=0
    while tried<4000 and min(found.values())<3:
        k=random.choice([2,3]);ex=[random.choice(forms) for _ in range(k)]
        if len({(f[0],f[1]) for f in ex})<k or (1,0,0) in ex: continue    # k distinct exceptional forms, none equal to x
        fs=ex+[(1,0,0)]*(p-k);c,d=random.choice(forms),random.choice(forms)
        gb=[d]+[c]*(p-1)
        if not all(ind(f,g) for f in fs for g in gb):continue
        tried+=1
        if ham(affine(fs,gb)):
            found[k]+=1
            if found[k]==1:print('symbol-Hamiltonian with',k,'exceptional stacks: stacks',[f[:2] for f in fs],'bands',[g[:2] for g in gb])
    print('tried',tried,'found',found)
