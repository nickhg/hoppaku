import itertools, numpy as np
syms=[(x,y) for x in range(3) for y in range(3)]
# functions F3^2 -> F3 orthogonal to coordinate y: for each y, values over x are a permutation
perms=list(itertools.permutations(range(3)))
def tab_from(choice, axis):
    # axis='y': for each y value, a perm over x
    f=[0]*9
    for i,(x,y) in enumerate(syms):
        f[i]= choice[y][x] if axis=='y' else choice[x][y]
    return tuple(f)
Fs=[tab_from(c,'y') for c in itertools.product(perms,repeat=3)]   # orthogonal to g0=y
Gs=[tab_from(c,'x') for c in itertools.product(perms,repeat=3)]   # orthogonal to f0=x
def orth(f,g): return len({(f[i],g[i]) for i in range(9)})==9
assert len(Fs)==216 and len(Gs)==216
C=np.array([[orth(f,g) for g in Gs] for f in Fs],dtype=np.int64)
M=C@C.T   # M[f1,f2] = |A(f1,f2)|
print("census", int((M**2).sum()))
