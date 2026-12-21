#!/usr/bin/env python3
"""Loop (holonomy) generators of the color layer, written independently of wc's holonomy.py.

Model: a position is a grid of tiles; a move swaps the two tiles of every matched
pair of one elementary trade (matching by row, column or box).  Tiles are named by
the cell they occupy in the base grid.  Grids are kept first-row-normalised by
relabeling symbols, which does not move tiles.  For every grid we remember the tile
arrangement along a spanning tree; every other edge gives a loop, i.e. a permutation
of the N*N tiles.  Output: a GAP file with the loop permutations and the partition
of tiles by base symbol.

usage: hol.py P Q all OUT.g            (every component of P x Q-box grids)
       hol.py 3 3 ball CAP GRIDS OUT.g (9x9: GRIDS has 'name<TAB>81 digits' lines; expand CAP grids)
"""
import sys
from itertools import combinations
from collections import deque
P, Q = int(sys.argv[1]), int(sys.argv[2])
N = P * Q
NN = N * N
ROW = [i // N for i in range(NN)]
COL = [i % N for i in range(NN)]
BOX = [(i // N // P) * P + (i % N) // Q for i in range(NN)]   # N/Q = P boxes per band
LINE = (ROW, COL, BOX)

def normalise(h):
    rel = [0] * N
    for i in range(N):
        rel[h[i]] = i
    return tuple(rel[v] for v in h)

def trades(g):
    """yield (cells of component, a, b) for every elementary trade of g"""
    where = [[] for _ in range(N)]
    for i, v in enumerate(g):
        where[v].append(i)
    for a, b in combinations(range(N), 2):
        left = set(where[a])
        while left:
            s = left.pop()
            comp = [s]
            stack = [s]
            inc = {s}
            while stack:
                x = stack.pop()
                other = where[b] if g[x] == a else where[a]
                for y in other:
                    if y not in inc and (ROW[x] == ROW[y] or COL[x] == COL[y] or BOX[x] == BOX[y]):
                        inc.add(y); comp.append(y); stack.append(y)
            left -= inc
            yield comp, a, b

def neighbours(g):
    """yield (normalised new grid, list of swapped cell pairs) for every move"""
    for comp, a, b in trades(g):
        h = list(g)
        for x in comp:
            h[x] = a + b - g[x]
        hn = normalise(h)
        acells = [x for x in comp if g[x] == a]
        bcells = [x for x in comp if g[x] == b]
        for line in LINE:
            byline = {line[y]: y for y in bcells}
            yield hn, [(x, byline[line[x]]) for x in acells]

def loops(g0, cap=None):
    """spanning tree from g0; returns (set of loop perms, grids seen, exhausted?)"""
    ident = tuple(range(NN))
    arr = {g0: ident}          # arr[g][cell] = tile now in that cell
    queue = deque([g0])
    gens = set()
    expanded = 0
    while queue and (cap is None or expanded < cap):
        g = queue.popleft(); expanded += 1
        A = arr[g]
        for h, pairs in neighbours(g):
            B = list(A)
            for x, y in pairs:
                B[x], B[y] = A[y], A[x]
            if h not in arr:
                arr[h] = tuple(B); queue.append(h)
            else:
                T = arr[h]
                inv = [0] * NN
                for cell, tile in enumerate(B):
                    inv[tile] = cell
                L = tuple(T[inv[t]] for t in range(NN))   # tile t -> tile the tree puts in t's place
                if L != ident:
                    gens.add(L)
    return gens, arr, not queue

def gap_perms(gens):
    return "[" + ",\n".join("PermList([" + ",".join(str(v + 1) for v in L) + "])" for L in sorted(gens)) + "]"

def gap_blocks(g0):
    return "[" + ",".join("[" + ",".join(str(i + 1) for i in range(NN) if g0[i] == d) + "]" for d in range(N)) + "]"

def enum_grids():
    out = []
    g = list(range(N)) + [-1] * (NN - N)
    used = [[set() for _ in range(N)] for _ in range(3)]
    for i in range(N):
        for k in range(3):
            used[k][LINE[k][i]].add(i)
    def rec(i):
        if i == NN:
            out.append(tuple(g)); return
        for v in range(N):
            if all(v not in used[k][LINE[k][i]] for k in range(3)):
                g[i] = v
                for k in range(3): used[k][LINE[k][i]].add(v)
                rec(i + 1)
                for k in range(3): used[k][LINE[k][i]].discard(v)
        g[i] = -1
    rec(N)
    return out

if sys.argv[3] == "all":
    out = open(sys.argv[4], "w")
    G = enum_grids()
    print("normalised grids", len(G), file=sys.stderr)
    done = set(); k = 0
    out.write("comps:=[];\n")
    for g0 in G:
        if g0 in done: continue
        gens, arr, ex = loops(g0)
        done |= set(arr); k += 1
        print("component", k, "grids", len(arr), "loop generators", len(gens), file=sys.stderr, flush=True)
        out.write("Add(comps, rec(name:=\"comp%d\", grids:=%d, exhausted:=true, blocks:=%s, gens:=\n%s));\n" % (k, len(arr), gap_blocks(g0), gap_perms(gens)))
else:
    cap = int(sys.argv[4])
    out = open(sys.argv[6], "w")
    out.write("comps:=[];\n")
    for line in open(sys.argv[5]):
        line = line.rstrip("\n")
        if not line.strip(): continue
        name, s = line.rsplit("\t", 1)
        g0 = normalise([int(ch) - 1 for ch in s.strip()])
        gens, arr, ex = loops(g0, cap)
        out.write("Add(comps, rec(name:=\"%s\", grids:=%d, exhausted:=%s, blocks:=%s, gens:=\n%s));\n" % (name, len(arr), "true" if ex else "false", gap_blocks(g0), gap_perms(gens)))
