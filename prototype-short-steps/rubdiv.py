"""Per ms, where a hit parts from the reference: |J short - J ref| per surface as a share of m|v|, the event path beside it; and the short-step hits (A rows) in the window."""
import csv,math,sys
B='C:/Pinball/VPX-Physics/runs/2026-11-19-standup-p2/bytes/bruns/run_%s_%s/'
idx={r['name']:r for r in csv.DictReader(open('C:/Pinball/VPX-Physics/runs/2026-11-01-roll-smooth/replay/index.csv'))}
tag=sys.argv[1]
for h in sys.argv[2:]:
    x=idx[h];ch=x['chunk'].replace('_','');t0=int(x['t0']);mv=.08*math.hypot(*[float(x[k]) for k in('vx','vy','vz')])
    def load(t):
        d={}
        for l in open(B%(t,ch)+'out/impulses.csv'):
            p=l.rstrip().split(',')
            if p[1]==h and t0-1<=int(p[0])<=t0+17: d.setdefault(p[2],{})[int(p[0])]=[float(v) for v in p[3:9]]
        return d
    R,S,V=load('l43rfe0'),load(tag),load('l43evf')
    def at(d,s,t):
        b=[0]*6
        for u in sorted(d.get(s,{})):
            if u<=t: b=d[s][u]
        return b
    srcs=[s for s in R if s not in('gravity','driver')]
    print('\n%s %s v %.2f vn %s'%(h,x['surf'],mv/.08,x['vn']), 'surfaces',srcs,'extra in short',[s for s in S if s not in R])
    for s in srcs:
        print('  %-15s short: %s'%(s[:15],' '.join('%5.3f'%(math.dist(at(R,s,t)[:3],at(S,s,t)[:3])/mv) for t in range(t0,t0+16))))
        print('  %-15s event: %s'%('',' '.join('%5.3f'%(math.dist(at(R,s,t)[:3],at(V,s,t)[:3])/mv) for t in range(t0,t0+16))))
    n=[(int(r['t0_ms'])-3003-t0,int(r['t_ms'])-3003-t0,r['item'],'why'+r['why'],'steps'+r['steps']) for r in csv.DictReader(open(B%(tag,ch)+'any_A.csv')) if r.get('b4_uJ') and -3<=int(r['t0_ms'])-3003-t0<=17]
    print('  short-step hits (start ms, end ms):',n)
