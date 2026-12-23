import csv,math
from collections import defaultdict
B='C:/Pinball/VPX-Physics/runs/2026-11-19-standup-p2/bytes/bruns/run_l43r2lg_%s/lh.csv'
idx={r['name']:r for r in csv.DictReader(open('C:/Pinball/VPX-Physics/runs/2026-11-01-roll-smooth/replay/index.csv'))}
F={x['hit']:x for x in csv.DictReader(open('fastjudge.csv'))}
L={}
for ch in('gorp0','gorp1','gorp4'):
    r=list(csv.reader(open(B%ch)))[1:]; L[ch]=[(int(x[0]),x[1],x[2],x[3]) for x in r if len(x)>3]
print('first rows',L['gorp0'][:4])
W={'1':'separated','2':'hold time over','3':'goes on','4':'late fail','0':'handed back','5':'5'}
for h in('Hgo0_63','Hgo4_27','Hgo1_55','Hgo0_38','Hgo4_58','Hgo4_20'):
    x=idx[h];t0=int(x['t0']);ch=x['chunk'].replace('_','')
    for off in(3003,):
        d=defaultdict(list)
        for t,p,w,s in L[ch]:
            if t0-1<=t-off<=t0+16: d[t-off-t0].append('%s/%s:%s'%(p,W.get(w,w),s.replace('playfield_mesh','PF')))
        print(h,x['surf'],{k:sorted(set(v)) for k,v in sorted(d.items())})
# all rubbers of the 3 chunks: handed back or not, against the error
G=defaultdict(list)
for h,x in F.items():
    ch=idx[h]['chunk'].replace('_','')
    if x['class']!='rubber' or ch not in L or not x['deg_l43r2']: continue
    t0,te=int(x['t0']),int(x['te'])
    w=[(t-3003-t0,p) for t,p,ww,s in L[ch] if t0<=t-3003<=te]
    b=[a for a,p in w if p=='back']; G['handed back in the hit' if b and min(b)<te-t0-0 else 'never handed back' if w else 'no short steps'].append((float(x['deg_l43r2']),h,b[:2],te-t0))
for k,v in G.items(): print('%-24s n %3d over 2 deg %2d mean %.2f max %.1f'%(k,len(v),sum(a[0]>2 for a in v),sum(a[0] for a in v)/len(v),max(a[0] for a in v)),sorted(v,reverse=True)[:6])
