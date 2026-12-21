# Handoff 57 B5: the six goals. For each goal, how often does a Train-me hop do what the label says?
import collections,sys,io,contextlib
src=open('human57.py').read().split("# 2. the diagonal case")[0]
with contextlib.redirect_stdout(io.StringIO()): exec(src)
free2=bfs(two)
ADJP=((0,1),(2,3),(0,2),(1,3))
def cnt(col,b): return C(col[i] for i in range(16) if BOX[i]==b)
def feats(s):
    col=s[1];Cb=[cnt(col,b) for b in range(4)];m=M[s]
    if len(m)==0:
        tt=any(Cb[x][c]==2 and Cb[y][c]==2 for x,y in ADJP for c in range(4))
        return dict(tt=tt)
    f=next(iter(m));nb=[b for b in range(4) if b!=f and b!=3-f];dg=3-f
    threes=sum(max(Cb[b].values())==3 for b in nb)
    tt=any(Cb[b][c]==2 and Cb[dg][c]==2 for b in nb for c in range(4))
    return dict(threes=threes,tt=tt)
def stage(s):
    if s in solved: return None
    if s in two: return 3
    if s in diag: return 'D'
    return 2 if M[s] else 1
def goal(s):
    st=stage(s);f=feats(s) if st in (1,2) else None
    if st is None: return None
    if st==1: return 2 if f['tt'] else 1
    if st==2: return 3 if f['threes'] else (5 if f['tt'] else 4)
    return 6 if st==3 else 'D'
def pattern(s):
    st=stage(s)
    if st==1: return [v for v in NB[s] if d1any[v]==d1any[s]-1]
    if st==2: return [v for v in NB[s] if keep(s,v) and v in d2 and d2[v]==d2[s]-1]
    if st==3: return [v for v in NB[s] if keep(s,v) and d3[v]==d3[s]-1]
    return [v for v in NB[s] if free2[v]==free2[s]-1]
def does(s,v,g):
    if g==1: return bool(M[v]) or feats(v)['tt']
    if g==2: return bool(M[v])
    if g==3: return v in two or feats(v)['threes']<feats(s)['threes']
    if g==4: return v in two or (len(M[v])==1 and feats(v)['tt'])
    if g==5: return v in two
    if g==6: return True
    return True
tab=collections.defaultdict(C);dist=collections.defaultdict(C)
for s in allc:
    g=goal(s)
    if g is None: continue
    pm=pattern(s);best=[v for v in pm if opt[v]==opt[s]-1];cand=best or pm
    ok=[does(s,v,g) for v in cand]
    tab[g]['positions']+=1;tab[g]['some candidate does it']+=any(ok);tab[g]['every candidate does it']+=all(ok)
    st=stage(s);dd={1:d1any,2:d2,3:d3,'D':free2}[st][s];dist[g][dd]+=1
for g in (1,2,3,4,5,6,'D'):
    t=tab[g];print("goal",g,"positions",t['positions'],"| hop can do what the label says: %.1f%%"%(100*t['some candidate does it']/t['positions']),"| every preferred hop does: %.1f%%"%(100*t['every candidate does it']/t['positions']),"| hops left in stage",sorted(dist[g].items()))
print("--- refined triggers: 'Finish' only when one hop finishes; with a two-and-two that is not lined up: 'Line up'")
def boxcols(s): return tuple(tuple(sorted(cnt(s[1],b).items())) for b in range(4))
def sd(s): return {1:d1any,2:d2,3:d3,'D':free2}[stage(s)][s]
def goal2(s):
    st=stage(s)
    if st in (None,3,'D'): return {None:None,3:'6 Finish','D':'D Reopen'}[st]
    f=feats(s);one=sd(s)==1
    if st==1: return '2 Finish a pond' if one else ('L1 Line up the two and two' if f['tt'] else '1 Get two groups of two')
    return '5 Finish the second pond' if one else ('3 Split the threes' if f['threes'] else ('L2 Line up the two and two' if f['tt'] else '4 Two groups of two again'))
def does2(s,v,g):
    k=g.split()[0]
    if k in('2','5','6','D'): return True
    if k=='1': return bool(M[v]) or feats(v)['tt']
    if k=='3': return v in two or feats(v)['threes']<feats(s)['threes']
    if k=='4': return v in two or feats(v)['tt']
    if k in('L1','L2'): return stage(v)==stage(s) and sd(v)==1   # after the hop, one hop finishes
tab=collections.defaultdict(C)
for s in allc:
    g=goal2(s)
    if g is None: continue
    pm=pattern(s);best=[v for v in pm if opt[v]==opt[s]-1];cand=best or pm
    ok=[does2(s,v,g) for v in cand]
    t=tab[g];t['n']+=1;t['some']+=any(ok);t['all']+=all(ok);t['neutral']+=any(boxcols(v)==boxcols(s) for v in cand)
for g in sorted(tab):
    t=tab[g];print("%-28s positions %6d | a preferred hop does what the label says: %5.1f%% | every one does: %5.1f%% | a preferred hop changes no colors: %5.1f%%"%(g,t['n'],100*t['some']/t['n'],100*t['all']/t['n'],100*t['neutral']/t['n']))
