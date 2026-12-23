"""Standard cases for the pad rule (pad_paper.py) on the playfield material: slide to roll, rolling on a slope, the slope between the two limits. Known answers beside."""
import math,sys
from multiprocessing import Pool
from pad_paper import *
def case(a):
    name,h=a; L=Law(7875,.5,0,.5,.05,.3,.8); n=[0,0,1.]
    def eq(N): return (N/L.kH)**(2/3)
    if name=='slide':
        o=run(L,n,[1.,0,0],[0.]*3,h,G=[0,0,-g],T=.14,d0=eq(m*g)); return '%-34s h %4.1f us: end speed %.4f (5/7 = 0.7143), slip %.1e m/s, made %.4f uJ, worst step loss below 0: %.1e uJ, changes %d'%('sliding ball to rolling',h*1e6,o['v'][0],math.sqrt(dot(o['u'],o['u'])),o['made']*1e6,o['neg']*1e6,o['flips'])
    th=math.radians(6.5 if name=='roll' else 42); G=[g*math.sin(th),0,-g*math.cos(th)]
    v0=[0.]*3 if name!='mid_s' else [.05,0,0]
    o=run(L,n,v0,[0.]*3,h,G=G,T=.05,d0=eq(m*g*math.cos(th)))
    acc=(o['v'][0]-v0[0])/.05; want=5/7*g*math.sin(th) if name!='mid_s' else g*math.sin(th)-.24*g*math.cos(th)
    return '%-34s h %4.1f us: acceleration %.4f (law %.4f), slip %.1e m/s, made %.4f uJ, worst step loss below 0: %.1e uJ, changes %d'%({'roll':'rolling from rest, 6.5 deg','mid_g':'steep slope, starts gripping','mid_s':'steep slope, starts sliding'}[name],h*1e6,acc,want,math.sqrt(dot(o['u'],o['u'])),o['made']*1e6,o['neg']*1e6,o['flips'])
if __name__=='__main__':
    with Pool(4) as p: print('\n'.join(p.map(case,[(c,h) for c in('slide','roll','mid_g','mid_s') for h in(1e-5,2.5e-6)],chunksize=1)))
