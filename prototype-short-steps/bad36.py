"""For each bench hit: consequence (mm) short steps / today, how the short stepper took it (A rows, l42sc), and in the traced chunks what the reads pressed (pieces, joins, piece changes)."""
import csv, glob, re
from collections import defaultdict
R='C:/Pinball/VPX-Physics/runs/'
def judge(tag):
    o={}
    for l in open(R+'2026-11-01-roll-smooth/judge_judge_%s.txt'%tag):
        p=l.split()
        if len(p)>8 and p[6].isdigit() and p[0].startswith('H') and p[3]=='t0' and '|' in p:
            f=l.split('|'); o[p[0]]=(p[1],p[2],int(p[4].rstrip(':')),int(p[6].rstrip(':')),None if p[-1]=='-' else float(p[-1]),float(p[-2]) if p[-2]!='-' else None,f[1].strip())
    return o
S,T=judge('l42ax'),judge('l42axtd')
idx={r['name']:r for r in csv.DictReader(open(R+'2026-11-01-roll-smooth/replay/index.csv'))}
print('index cols',list(next(iter(idx.values())).keys()))
A=defaultdict(list)
for d in glob.glob(R+'2026-11-19-standup-p2/bytes/bruns/run_l42sc_*/any_A.csv'):
    ch=re.search(r'l42sc_(\w+)',d).group(1)
    for r in csv.DictReader(open(d)):
        if r.get('t0_ms') and r.get('b4_uJ'): A[ch].append(r)
H=next(csv.reader(open(R+'2026-12-21-lead42/anytrace_strp2_steps.csv')))
tr=defaultdict(list)   # chunk -> hits: (t, item, stats)
for ch in ('strp2','gorp3','strp5','gorp4'):
    cur=None
    for p in csv.reader(open(R+'2026-12-21-lead42/anytrace_%s_steps.csv'%ch)):
        if p[0]=='kind': continue
        if p[0]=='H': 
            cur=dict(t=int(p[1]),item=p[2],np=0,nn=0,nl=0,nc=0,ch=0,n=0); tr[ch].append(cur); continue
        if cur is None: continue
        # columns shift by: step rows have no kind; header kind,t_ms,item,bal,why|step -> step at 0
        off=4
        g=lambda k:p[H.index(k)-off]
        try:
            cur['np']=max(cur['np'],int(g('npat0')),int(g('npat1'))); cur['nn']=max(cur['nn'],int(g('nn0')),int(g('nn1'))); cur['nl']=max(cur['nl'],int(g('nl0')),int(g('nl1')))
            cur['nc']=max(cur['nc'],int(g('c'))+1); cur['ch']+= g('pc0')!=g('pc1') and g('pc0')!='-1' and g('pc1')!='-1'; cur['n']+=1
        except (IndexError,ValueError): pass
    
OFF=0
rows=[]
for h,(surf,cls,t0,te,cons,deg,ref) in S.items():
    if cons is None: continue
    ch=idx[h]['chunk'].replace('_','')
    a=[r for r in A[ch] if t0-2<=int(r['t0_ms'])-3003<=te+1 ] 
    tt=[x for x in tr.get(ch,[]) if t0-2<=x['t']-3003<=te+2]
    rows.append((cons,T[h][4] if h in T else None,h,surf,cls,t0,te,deg,a,tt,ch))
rows.sort(key=lambda r:-r[0])
for r in rows[:36]:
    print('%6.2f %5.2f %-9s %-20s %-7s len %3d ms deg %5.2f | '%(r[0],r[1] or -1,r[2],r[3],r[4],r[6]-r[5],r[7])+' ; '.join('%s nc%s why%s n%s c%s bal%s'%(x['item'],x['nc'],x['why'],x['steps'],x['cycles'],x['bal2_uJ']) for x in r[8][:4]),'| TR',[ (x['item'],'pat',x['np'],'nodes',x['nn'],'links',x['nl'],'nc',x['nc'],'chg',x['ch']) for x in r[9]][:3])
print('\nGROUPS (hits with a next contact)')
def st(n,v):
    v=[r for r in v]; c=sorted(r[0] for r in v); d=sorted(r[1] for r in v if r[1] is not None)
    if c: print('  %-52s n %3d over1 %2d median %.3f | today over1 %2d median %.3f'%(n,len(c),sum(x>1 for x in c),c[len(c)//2],sum(x>1 for x in d),d[len(d)//2]))
for cls in ('playfield','ramp','rubber','wall'):
    q=[r for r in rows if r[4]==cls]
    own=lambda r:[x for x in r[8] if r[3] in x['item']]
    st(cls+' all',q)
    st(cls+' taken by short steps',[r for r in q if any(int(x['why'])<10 for x in own(r))])
    st(cls+' not taken (no own row / refused)',[r for r in q if not any(int(x['why'])<10 for x in own(r))])
    st(cls+' taken, two bodies at once (nc>1 or a+b)',[r for r in q if any(int(x['why'])<10 and (int(x['nc'])>1 or '+' in x['item']) for x in own(r))])
    st(cls+' taken, one body only',[r for r in q if own(r) and all(int(x['why'])<10 and int(x['nc'])==1 and '+' not in x['item'] for x in own(r))])
    t=[r for r in q if r[9]]
    st(cls+' traced: >1 piece node or patch',[r for r in t if any(x['np']>1 or x['nn']>1 for x in r[9])])
    st(cls+' traced: always one piece',[r for r in t if all(x['np']<=1 and x['nn']<=1 for x in r[9])])
