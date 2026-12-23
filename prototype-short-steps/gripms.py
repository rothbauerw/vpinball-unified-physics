"""Per ms: each surface's push, sideways force and their ratio (from the impulse logs), reference and short steps; the ratio at mu means sliding. Spin of the ball beside."""
import csv,math,sys
B='C:/Pinball/VPX-Physics/runs/2026-11-19-standup-p2/bytes/bruns/run_%s_%s/out/'
idx={r['name']:r for r in csv.DictReader(open('C:/Pinball/VPX-Physics/runs/2026-11-01-roll-smooth/replay/index.csv'))}
tag=sys.argv[1]
for h in sys.argv[2:]:
    x=idx[h];ch=x['chunk'].replace('_','');t0=int(x['t0']);n=[float(x[k]) for k in('nx','ny','nz')]
    def load(t):
        d={};w={}
        for l in open(B%(t,ch)+'impulses.csv'):
            p=l.rstrip().split(',')
            if p[1]==h and t0-1<=int(p[0])<=t0+15: d.setdefault(p[2],{})[int(p[0])]=[float(v) for v in p[3:9]]
        for r in csv.DictReader(open(B%(t,ch)+'balls.csv')):
            if r['ball']==h and t0<=int(r['t_ms'])<=t0+15: w[int(r['t_ms'])]=[float(r[k]) for k in('vx','vy','vz','wx','wy','wz')]
        return d,w
    D={k:load(k) for k in('l43rfe0',tag)}
    print('\n',h,x['surf'],'normal %.3f %.3f %.3f'%tuple(n))
    for t in range(t0,t0+14):
        o=[]
        for k in D:
            d,w=D[k]
            for s,nn in((x['surf'],n),('playfield_mesh',[0,0,1])):
                a=d.get(s,{}).get(t);b=d.get(s,{}).get(t-1,[0]*6)
                if a is None: o.append('   -              ');continue
                J=[(a[i]-b[i])*1e3 for i in range(3)]; N=sum(J[i]*nn[i] for i in range(3)); T=math.sqrt(max(0,sum(q*q for q in J)-N*N)); o.append('%6.2f %6.3f %5.3f'%(N,T,T/N if N>0.02 else 0))
            q=w.get(t); o.append('w %6.1f %6.1f %6.1f'%tuple(q[3:]) if q else '')
        print('  %3d ref | %s | %s | %s || short | %s | %s | %s'%(t-t0,*o))
