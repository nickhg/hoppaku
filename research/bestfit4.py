src=open('clean4.py').read().split("dc=dist(T3,clean)")[0]
exec(src)
from collections import Counter
anyh=lambda u,v,cr:True
d1=dist(T1,clean);d2=dist(T2,lockc);d3=dist(T3,lockc);f2=dist(T2,clean)
res={}
for s in S:
    m=M[s]
    if len(m)==4: continue
    if any(a<=m for a in ADJ): st=3
    elif s in diag: st='D'
    elif len(m)>=1: st=2
    else: st=1
    best=[(v,cr) for v,cr in N[s].items() if d[v]==d[s]-1]
    def fits(v,cr):
        if cr>2: return False
        if st=='D': return f2[v]==f2[s]-1
        if not m<=M[v]: return False
        return {1:d1,2:d2,3:d3}[st].get(v,99)=={1:d1,2:d2,3:d3}[st][s]-1
    res.setdefault(st,Counter())[any(fits(v,cr) for v,cr in best)]+=1
for st in (1,2,3,'D'):
    c=res[st];print(st,c[True]+c[False],c[True],"%.1f%%"%(100*c[True]/(c[True]+c[False])))
