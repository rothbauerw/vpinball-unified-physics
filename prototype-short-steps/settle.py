import csv,math,sys
from collections import defaultdict
def L(n):
    d=defaultdict(list)
    for r in csv.DictReader(open('play/run_%s/out/balls.csv'%n)):
        if r['vx']: d[r['ball']].append([int(r['t_ms'])]+[float(r[k]) for k in('x','y','z','vx','vy','vz','wx','wy','wz')])
    return d
def show(names,balls):
    D={n:L(n) for n in names}
    for b in balls:
        for n in D:
            r=D[n].get(b)
            if not r: print(b,n,'none'); continue
            t0=r[0][0]; sp=lambda x:math.hypot(*x[4:7])/18.53
            still=next((x[0]-t0 for i,x in enumerate(r) if i+50<len(r) and all(sp(y)<.001 and math.hypot(*y[7:])<.2 for y in r[i:i+50])),None)
            q=r[-1]; print(b,'%-8s still at %5s ms | rests at x %.3f y %.3f z %.4f | top speed in the last 200 ms %.5f m/s, spin %.3f'%(n,still,q[1],q[2],q[3],max(sp(y) for y in r[-200:]),math.hypot(*q[7:])))
import os
g=lambda n,k:next((l[:170] for l in open('play/%s.gs.txt'%n,errors='replace') if k in l),'') if os.path.exists('play/%s.gs.txt'%n) else ''
show(['gcA','gcB','gcC','gcD'],['C0','C1','C2']); show(['seatS1','seat1','seatOG','seat0'],['S0','S1','S2'])
for n in('gcA','gcB','gcC','gcD','seatS1','seat1','seatOG'):
    print(n,' '.join(g(n,'us/cycle').split()[4:16]),'|',g(n,'soft_sink solves')[:36].strip())
