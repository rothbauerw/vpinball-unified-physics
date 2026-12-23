"""judge_hit.py's consequence (mm) and exit direction error for any runs, each file read once, chunks in parallel. Usage: python fastjudge.py <ref tag> <tag> [<tag> ...] [chunks=gorp4,strp2] ; writes fastjudge.csv.
The rules are judge_hit.py's own (its judge / parts / err code is executed, only its file loading is replaced)."""
import csv, math, sys, os
from multiprocessing import Pool
J='C:/Pinball/VPX-Physics/runs/2026-11-01-roll-smooth/judge_hit.py'
def work(a):
    chunk,ref,tags=a
    src=open(J).read().split('lines, apart, rows = [], [], []')[0]
    sys.argv=['x',ref,ref,ref,ref,ref]
    g={'__file__':J,'__name__':'jh'}; exec(compile(src,J,'exec'),g)
    raw=g['load']; keep={}
    def load(tag,c):
        if (tag,c) not in keep: keep[(tag,c)]=raw(tag,c)
        return keep[(tag,c)]
    g['load']=load; out=[]
    for h in g['hits']:
        if h['chunk'].replace('_','')!=chunk: continue
        r=g['judge'](ref,h)
        if r['status']!='ok': continue
        pr=g['parts'](h,r); row=[h['name'],h['surf'],h['class'],h['t0'],r['te'],r['dist']]
        for t in tags:
            x=g['judge'](t,h)
            if x['status'] not in ('ok',): row+=[None,None]; continue
            e=g['err'](g['parts'](h,x),pr)['exitDeg']
            row+=[e, None if r['dist'] is None or math.isnan(e) else math.radians(e)*r['dist']]
        out.append(row)
    return out
if __name__=='__main__':
    A=[a for a in sys.argv[1:] if not a.startswith('chunks=')]; ref,tags=A[0],A[1:]
    ch=[c for a in sys.argv if a.startswith('chunks=') for c in a[7:].split(',')] or [t+'rp%d'%i for t in ('go','st') for i in range(6)]
    with Pool(4) as p: rows=[r for x in p.map(work,[(c,ref,tags) for c in ch],chunksize=1) for r in x]
    w=csv.writer(open('fastjudge.csv','w',newline='')); w.writerow(['hit','surf','class','t0','te','dist']+[k+t for t in tags for k in ('deg_','mm_')]); w.writerows(rows)
    print('hits',len(rows))
    for cls in ('playfield','ramp','rubber','wall','ALL'):
        q=[r for r in rows if cls in ('ALL',r[2])]
        print('%-9s'%cls,' | '.join('%s n %d over1 %d mean %.3f max %.2f'%(t,len(v),sum(x>1 for x in v),sum(v)/len(v),max(v)) for i,t in enumerate(tags) for v in [[r[7+2*i] for r in q if r[7+2*i] is not None]]))
    print('exit direction, every hit:')
    for cls in ('playfield','ramp','rubber','wall','ALL'):
        q=[r for r in rows if cls in ('ALL',r[2])]
        print('%-9s'%cls,' | '.join('%s n %d over2deg %d mean %.2f max %.1f'%(t,len(v),sum(x>2 for x in v),sum(v)/len(v),max(v)) for i,t in enumerate(tags) for v in [[r[6+2*i] for r in q if r[6+2*i] is not None]]))
