"""Saved per-step traces (lead 42's anytrace, old slide rule): for a pressed step, how far the read's depth really changes per move along its normal: ratio = -dd / (n . dx mean), from the
push's book b1 = fe (nm + dd) (fe the mean elastic force, Hertz plastic kH d^1.5). 1 = the depth's slope is the unit normal, as the short stepper assumes; under 1 = weaker (a fold)."""
import csv,math
Es=2500e6/(1-.35**2);R=.01349375;kH=4/3*Es*math.sqrt(R)
P='C:/Pinball/VPX-Physics/runs/2026-12-21-lead42/anytrace_%s_steps.csv'
H=next(csv.reader(open(P%'strp2')));col={k:i-4 for i,k in enumerate(H)}
want={'strp2':[('Wall59',11204,3)],'gorp4':[('RightLane1',None,2)],'gorp3':[('Wall10',None,1)]}
def rows(ch):
    cur=None;out=[]
    for p in csv.reader(open(P%ch)):
        if p[0]=='kind': continue
        if p[0]=='H': cur=(int(p[1]),p[2],p[3],[]);out.append(cur);continue
        if cur and len(p)>45: cur[3].append(p)
    return out
idx=[r for r in csv.DictReader(open('C:/Pinball/VPX-Physics/runs/2026-11-01-roll-smooth/replay/index.csv')) if r['name'] in('Hst2_36','Hgo4_17')]
print([(r['name'],r['surf'],r['t0'],r['chunk'],'n %.3f %.3f %.3f'%tuple(float(r[k]) for k in('nx','ny','nz'))) for r in idx])
def show(ch,t,item):
    for T,it,bal,S in rows(ch):
        if item in it and abs(T-3003-t)<=2:
            print('\n',ch,T,it,'balance',bal,'steps',len(S))
            for p in S[:60:3]:
                g=lambda k:p[col[k]]
                d0,d1=float(g('d0_um'))*1e-6,float(g('d1_um'))*1e-6
                b1=float(g('b1'))*1e-6
                fe=.5*(kH*max(d0,0)**1.5+kH*max(d1,0)**1.5); dd=d1-d0
                nm=b1/fe-dd if fe>0 and d0>0 and d1>0 else None
                print('  step %3s h %6s d %7.2f -> %7.2f um pieces %s->%s n (%s %s %s) turn %s | ratio %s | bal %s'%(p[0],g('h_us')[:6],d0*1e6,d1*1e6,g('npat0'),g('npat1'),g('n1x')[:6],g('n1y')[:6],g('n1z')[:6],g('dn_deg')[:5],'%.3f'%(-dd/nm) if nm and abs(dd)>2e-7 else '-',g('step_bal_uJ')))
for r in idx: show(r['chunk'].replace('_',''),int(r['t0']),r['surf'])
print('\nALL traced hits, fixed plastic surfaces only (not rubber / playfield): slope ratio by how many places are pressed; and the hits by balance')
import statistics as st
one,two=[],[];hb=[]
for ch in('strp2','gorp3','strp5','gorp4'):
    for T,it,bal,S in rows(ch):
        mp=0
        for p in S:
            g=lambda k:p[col[k]]
            nm_=g('item')
            if 'ubber' in nm_ or 'playfield' in nm_ or 'Peg' in nm_: continue
            a,b=int(g('npat0')),int(g('npat1')); nn=max(int(g('nn0')),int(g('nn1'))); mp=max(mp,a,b,nn)
            d0,d1=float(g('d0_um'))*1e-6,float(g('d1_um'))*1e-6
            if d0<3e-6 or d1<3e-6 or abs(d1-d0)<1e-6: continue
            dd=d1-d0; fe=.5*kH*(d0**1.5+d1**1.5); nm=float(g('b1'))*1e-6/fe-dd
            (two if min(int(g('nn0')),int(g('nn1')))>=2 else one if nn==1 else []).append(-dd/nm)
        if mp and abs(float(bal))>1: hb.append((abs(float(bal)),mp,it))
for k,v in(('one place',one),('two or more',two)): v.sort(); print('  %-12s steps %5d ratio median %.3f, 5-95 %% %.3f - %.3f'%(k,len(v),v[len(v)//2],v[len(v)//20],v[-len(v)//20]))
for lo in(1,10,100,1000): q=[x for x in hb if x[0]>=lo]; print('  hits over %4d uJ in the old book: %3d, pressing two or more places %3d'%(lo,len(q),sum(x[1]>1 for x in q)))
