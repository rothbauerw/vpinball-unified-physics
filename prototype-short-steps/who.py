import csv,math,sys
from collections import defaultdict,Counter
exec(open('firstdiff.py').read().split("for i in range(1")[0])
for on,off in(('iJ1','iJ0'),('iM1','iM0')):
    a,b=load(on),load(off); I={}
    for n in(on,off):
        d=defaultdict(dict)
        for l in open('play/run_%s/out/impulses.csv'%n):
            p=l.rstrip().split(',')
            if p[0].isdigit(): d[(p[1],p[2])][int(p[0])]=[float(x) for x in p[3:6]]
        I[n]=d
    C=defaultdict(list)
    for q in a:
        f=next((t for t in sorted(set(a[q])&set(b[q])) if math.dist(a[q][t],b[q][t])>1e-3),None)
        if f is None: continue
        best=None
        for (bb,s) in set(I[on])|set(I[off]):
            if bb!=q or s in('gravity','driver'): continue
            g=lambda n:[x-y for x,y in zip(I[n].get((q,s),{}).get(f+2,[0]*3),I[n].get((q,s),{}).get(f-1,[0]*3))]
            e=math.dist(g(on),g(off)); 
            if best is None or e>best[0]: best=(e,s,math.hypot(*g(on))/.08,math.hypot(*g(off))/.08)
        dv=math.dist(a[q][f+3][3:],b[q][f+3][3:])/18.53 if f+3 in a[q] and f+3 in b[q] else 0
        C[best[1]].append((round(dv,4),q,round(best[2],2),round(best[3],2)))
    print(on,'surface: balls first changed there; largest changes (speed change m/s, ball, push with rule, push without, as speed)')
    for s,v in sorted(C.items(),key=lambda x:-max(x[1])[0]): print('   %-24s %2d balls | %s'%(s,len(v),sorted(v,reverse=True)[:4]))
