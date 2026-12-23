import csv,math,sys
from collections import defaultdict
def L(n):
    d=defaultdict(list)
    for r in csv.DictReader(open('play/run_%s/out/balls.csv'%n)):
        if r['vx']: d[r['ball']].append([int(r['t_ms'])]+[float(r[k]) for k in('x','y','z','vx','vy','vz','wx','wy','wz')])
    return d
D={n:L(n) for n in sys.argv[1:]}
for b in D[sys.argv[1]]:
    for n in D:
        r=D[n].get(b)
        if not r: print(b,n,'none');continue
        t0=r[0][0];x0,y0,rh=(330,1000,10) if b[0]=='A' else (500,1000,5); sp=lambda x:math.hypot(*x[4:7])/18.53
        off=[math.hypot(x[1]-x0,x[2]-y0)*.53975 for x in r]; out=next((x[0]-t0 for x,o in zip(r,off) if o>rh+1),None)
        still=next((x[0]-t0 for i,x in enumerate(r) if i+50<len(r) and all(sp(y)<.001 and math.hypot(*y[7:])<.1 for y in r[i:i+50])),None)
        w=lambda t:math.hypot(*r[min(t,len(r)-1)][7:])
        print('%-7s %-7s %-24s | spin 0/20/50/200/600 ms %5.2f %5.2f %5.2f %5.2f %5.2f | end: off centre %.3f mm, bottom %.3f mm'%(b,n,'OUT at %s'%out if out is not None else 'stays, still at %s'%still,w(0),w(20),w(50),w(200),w(600),off[-1],(r[-1][3]-25)*.53975))
