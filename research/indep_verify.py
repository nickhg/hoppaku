#!/usr/bin/env python3
"""Independent verifier for the trade-isolated ('frozen') 9x9 grids in handoff 43.

Written from scratch; shares no code with hunt2.cpp or verify_frozen.py.
For each grid it checks, independently:
  (a) it is a valid 9x9 sudoku solution (rows, cols, 3x3 boxes all = {1..9});
  (b) first row is normalised to 123456789;
  (c) the stack/band profile (k0..k5), each in 0..3;
  (d) for every one of the 36 symbol pairs, the 'conjugate graph' on the 18
      cells holding one of the two symbols is a *single connected component*
      (i.e. the grid is trade-isolated / has no proper two-symbol trade).

Conjugate graph: vertices = the 18 cells containing symbol a or b.
Edge between two cells iff they share a row, a column, or a 3x3 box AND hold
opposite symbols. (Each unit contains exactly one a-cell and one b-cell, so a
pair is "entwined" when these local swaps chain into one component.)
"""
import sys
from collections import Counter, deque

def parse(s):
    return [int(c) for c in s]          # 0..80, values 1..9

def units_of(i):
    r, c = divmod(i, 9)
    box = (r // 3) * 3 + c // 3
    return r, c, box

def is_valid(g):
    rows = [set() for _ in range(9)]
    cols = [set() for _ in range(9)]
    boxs = [set() for _ in range(9)]
    for i, v in enumerate(g):
        r, c, b = units_of(i)
        rows[r].add(v); cols[c].add(v); boxs[b].add(v)
    full = set(range(1, 10))
    return all(x == full for x in rows + cols + boxs)

def parity(p):
    # sign (as 0/1) of the permutation given by the 3 values p[0],p[1],p[2]
    inv = (p[0] > p[1]) + (p[0] > p[2]) + (p[1] > p[2])
    return inv & 1

def profile(g):
    """Return 6-tuple (stack0,1,2, band0,1,2) of #even-holonomy symbols /3.

    For a stack s: for each symbol d, record in which of the 3 columns of the
    stack d sits, indexed by band (row-block). That is a permutation of the 3
    bands onto the 3 in-stack column positions; count the even ones.
    Symmetrically for bands.
    """
    k = []
    # stacks: columns 3s..3s+2 ; position = within-stack column index by band
    for s in range(3):
        even = 0
        for d in range(1, 10):
            p = [0, 0, 0]
            for i, v in enumerate(g):
                if v == d:
                    r, c = divmod(i, 9)
                    if c // 3 == s:
                        p[r // 3] = c % 3
            even += 1 - parity(p)
        assert even % 3 == 0
        k.append(even // 3)
    # bands: rows 3b..3b+2 ; position = within-band row index by stack
    for b in range(3):
        even = 0
        for d in range(1, 10):
            p = [0, 0, 0]
            for i, v in enumerate(g):
                if v == d:
                    r, c = divmod(i, 9)
                    if r // 3 == b:
                        p[c // 3] = r % 3
            even += 1 - parity(p)
        assert even % 3 == 0
        k.append(even // 3)
    return tuple(k)

def pair_components(g, a, b):
    """Number and sizes of connected components of the conjugate graph for (a,b)."""
    cells = [i for i, v in enumerate(g) if v == a or v == b]
    cellset = set(cells)
    # adjacency: build opposite-symbol neighbour via each unit
    # index the a-cell and b-cell of every unit
    adj = {i: set() for i in cells}
    # For each of rows, cols, boxes: within a unit the a-cell and b-cell are one edge.
    for kind in range(3):
        buckets_a = {}
        buckets_b = {}
        for i in cells:
            r, c, box = units_of(i)
            u = (r, c, box)[kind]
            if g[i] == a:
                buckets_a[u] = i
            else:
                buckets_b[u] = i
        for u, ia in buckets_a.items():
            ib = buckets_b.get(u)
            if ib is not None:
                adj[ia].add(ib); adj[ib].add(ia)
    # connected components
    seen = set(); comps = []
    for start in cells:
        if start in seen:
            continue
        q = deque([start]); seen.add(start); size = 0
        while q:
            x = q.popleft(); size += 1
            for y in adj[x]:
                if y not in seen:
                    seen.add(y); q.append(y)
        comps.append(size)
    return comps

def main(path):
    grids = []
    declared_profiles = []
    for line in open(path):
        line = line.strip()
        if not line:
            continue
        toks = line.split()
        s = toks[-1]
        # parse declared profile "(a,b,c,d,e,f)"
        dp = toks[2].strip("()")
        declared_profiles.append(tuple(int(x) for x in dp.split(",")))
        assert len(s) == 81, s
        grids.append(s)

    n = len(grids)
    distinct = set(grids)
    profs = set()
    mixed_counts = []
    bad = 0
    prof_mismatch = 0
    for idx, s in enumerate(grids):
        g = parse(s)
        assert is_valid(g), f"grid {idx} invalid"
        assert s[:9] == "123456789", f"grid {idx} first row not normalised: {s[:9]}"
        p = profile(g)
        if p != declared_profiles[idx]:
            prof_mismatch += 1
        profs.add(p)
        mixed_counts.append(sum(1 for x in p if x in (1, 2)))
        # all 36 pairs single component of 18
        for a in range(1, 10):
            for b in range(a + 1, 10):
                comps = pair_components(g, a, b)
                if comps != [18]:
                    bad += 1
                    print(f"  grid {idx} pair ({a},{b}) NOT single-18: {comps}")
    extreme = sum(1 for p in profs if all(x in (0, 3) for x in p))
    print(f"grids read: {n}; distinct (first-row-normalised strings): {len(distinct)}")
    print(f"all valid, first row normalised: {bad == 0 and True}")
    print(f"pairs failing single-18 test: {bad}")
    print(f"declared-profile mismatches (my profile != file's): {prof_mismatch}")
    print(f"distinct profiles: {len(profs)}; extreme among them: {extreme}")
    print(f"mixed-coordinate distribution: {sorted(Counter(mixed_counts).items())}")
    print(f"all-six-mixed grids: {sum(1 for m in mixed_counts if m == 6)}")

if __name__ == "__main__":
    main(sys.argv[1])
