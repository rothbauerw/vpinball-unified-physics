"""The hits still over 2 deg (l43p1f) against l43rfe0: who stepped them (A rows), which part of the impulse is off (fractions of m|v|), and the event path alone (l43evf)."""
import csv,math,sys,re
from collections import defaultdict
fj={x['hit']:x for x in csv.DictReader(open('fastjudge.csv'))}
J='C:/Pinball/VPX-Physics/runs/2026-11-01-roll-smooth/judge_hit.py'
src=open(J).read().split('lines, apart, rows = [], [], []')[0]; sys.argv=['x']+['l43rfe0']*5; g={'__file__':J}; exec(src,g)
raw=g['load'];K={}
def load(t,c):
    if (t,c) not in K: K[(t,c)]=raw(t,c)
    return K[(t,c)]
g['load']=load
A=defaultdict(list)
for ch in('gorp1','gorp4','strp2','strp4'):
    for r in csv.DictReader(open('C:/Pinball/VPX-Physics/runs/2026-11-19-standup-p2/bytes/bruns/run_l43p1f_%s/any_A.csv'%ch)):
        if r.get('b4_uJ'): A[ch].append(r)
D=lambda a,b:math.dist(a,b)
out=[]
for h in g['hits']:
    x=fj.get(h['name'])
    if not x or h['class'] not in('rubber','wall'): continue
    ch=h['chunk'].replace('_',''); t0=int(h['t0']); R=g['judge']('l43rfe0',h); te=R['te']; pr=g['parts'](h,R)
    v=[float(h[k]) for k in('vx','vy','vz')]; sp=math.hypot(*v)
    row=[]
    for t in('l43p1f','l43evf','l43tdfe0'):
        q=g['judge'](t,h); p=g['parts'](h,q); imp=load(t,ch)[0][h['name']]; ir=load('l43rfe0',ch)[0][h['name']]
        pf=lambda im,k:[g['at'](im[k],te)[0][i]/(.08*sp) if k in im else 0. for i in range(3)]
        n=[float(h[k]) for k in('nx','ny','nz')]
        row.append((float(x['deg_'+t]),p['bounce']-pr['bounce'],D(p['slide'],pr['slide']),D(p['spin'],pr['spin']),D(pf(imp,'playfield_mesh'),pf(ir,'playfield_mesh')),q['te']))
    a=[r for r in A[ch] if h['surf'] in r['item'] and t0-2<=int(r['t0_ms'])-3003<=te+1]
    out.append((h,te-t0,pr,row,a,'playfield_mesh' in load('l43rfe0',ch)[0][h['name']] ,math.hypot(*pr['slide'])))
def tag(a): return 'not taken' if not a else '+'.join(('refused' if int(r['why'])>=10 else 'late' if r['why']=='4' else 'hold' if r['why']=='2' else 'sep')+'(%s)'%r['steps'] for r in a[:3])
out.sort(key=lambda o:-o[3][0][0])
for h,l,pr,row,a,pfl,sl in out[:26]:
    print('%-8s %-14s vn %.2f v %.2f len %2d %-22s b %.2f sl %.2f | '%(h['name'],h['surf'][:14],float(h['vn'] or 0),math.hypot(*[float(h[k]) for k in('vx','vy','vz')]),l,tag(a),pr['bounce'],sl)+' || '.join('%5.2f deg b %+.3f s %.3f sp %.3f pf %.3f te%+d'%(*r[:5],r[5]-int(h['t0'])-l) for r in row[:2]))
print('\nrubbers by who stepped them: n, over 2 deg, mean deg (short / event path / today)')
G=defaultdict(list)
for o in out:
    if o[0]['class']=='rubber': G[re.sub(r'\(\d+\)','',tag(o[4]))].append(o)
for k,v in G.items(): print('  %-22s %3d  %2d  %.2f / %.2f / %.2f | mean length %.1f ms'%(k,len(v),sum(o[3][0][0]>2 for o in v),*[sum(o[3][i][0] for o in v)/len(v) for i in range(3)],sum(o[1] for o in v)/len(v)))
