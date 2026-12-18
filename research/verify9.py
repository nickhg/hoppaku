"""Verify explicit Sudoku witnesses for every ordered stack/band profile."""
import json
from pathlib import Path
from collections import deque
def valid(s):
    assert len(s)==81
    U=set(range(9))
    assert all(set(s[r*9:r*9+9])==U for r in range(9))
    assert all(set(s[c::9])==U for c in range(9))
    assert all({s[r*9+c] for r in range(b*3,b*3+3) for c in range(st*3,st*3+3)}==U for b in range(3) for st in range(3))
def parity(p):return sum(x>y for i,x in enumerate(p) for y in p[i+1:])%2
def profile(s):
    t=[[[None]*3 for d in range(9)] for st in range(3)]
    b=[[[None]*3 for d in range(9)] for band in range(3)]
    for i,d in enumerate(s):
        r,c=divmod(i,9);t[c//3][d][r//3]=c%3;b[r//3][d][c//3]=r%3
    def k(P):
        assert all(sorted(p)==[0,1,2] for p in P)
        k=sum(not parity(p) for p in P);assert k%3==0
        return k//3
    return tuple(k(P) for P in t+b)
def trans(s):return tuple(s[r+9*c] for r in range(9) for c in range(9))
def rows(s,p):return tuple(s[r*9+c] for r in p for c in range(9))
def cols(s,p):return trans(rows(trans(s),p))
def gen(s):
    for band in range(3):
        p=list(range(9));i=band*3;p[i],p[i+1]=p[i+1],p[i]
        yield rows(s,p);yield cols(s,p)
    for band in range(2):
        p=list(range(9));i=band*3;p[i:i+6]=p[i+3:i+6]+p[i:i+3]
        yield rows(s,p);yield cols(s,p)
    yield trans(s)
data=json.loads(Path(__file__).with_name('witness9.json').read_text())
seen={};q=deque()
def insert(s):
    p=profile(s)
    if p not in seen:
        valid(s);seen[p]=s;q.append(s)
for item in data:
    s=tuple(item['grid']);valid(s);assert profile(s)==tuple(item['profile']);insert(s)
while q:
    for s in gen(q.popleft()):insert(s)
assert len(seen)==4**6
print(f'Validated explicit Sudoku witness for each of {len(seen)} distinct profiles.')
