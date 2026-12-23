import csv,math,sys
src=open('C:/Pinball/VPX-Physics/runs/2026-11-01-roll-smooth/judge_hit.py').read().split('lines, apart, rows = [], [], []')[0]
sys.argv=['x']+['l42axref']*5
g={'__file__':'C:/Pinball/VPX-Physics/runs/2026-11-01-roll-smooth/judge_hit.py'}; exec(src,g)
raw=g['load'];K={}
g['load']=lambda t,c:K.setdefault((t,c),None) or K.__setitem__((t,c),raw(t,c)) or K[(t,c)]
want='Hst4_43 Hst1_25 Hst3_5 Hst2_23 Hst2_37 Hst2_17 Hst2_33 Hst0_1 Hst2_36 Hgo1_44 Hgo5_28'.split()
for h in g['hits']:
    if h['name'] not in want: continue
    print(h['name'],h['surf'],'n (%.3f %.3f %.3f) vn %s v (%.2f %.2f %.2f) w (%s %s %s)'%(*[float(h[k]) for k in('nx','ny','nz')],h['vn'],*[float(h[k]) for k in('vx','vy','vz')],h['wx'],h['wy'],h['wz']))
    for t in ('l42axref','l43s05','l42ax','l42axevt'):
        r=g['judge'](t,h);p=g['parts'](h,r)
        imp=g['load'](t,h['chunk'].replace('_',''))[0][h['name']]
        oth={s:'%.4f'%math.hypot(*g['at'](imp[s],r['te'])[0]) for s in imp if s!=h['surf'] and s!='gravity' and math.hypot(*g['at'](imp[s],r['te'])[0])>1e-6}
        print('   %-9s te %d bounce %.4f slide (%s) spin (%s) vout (%s) others %s'%(t,r['te'],p['bounce'],' '.join('%.4f'%x for x in p['slide']),' '.join('%.4f'%x for x in p['spin']),' '.join('%.3f'%x for x in p['vout']),oth))
