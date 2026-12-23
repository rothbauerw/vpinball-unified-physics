"""Same play with a rule on and off: per ball, the first ms its speed differs, and how far speed and place differ 20 and 100 ms later (before the usual butterfly growth). python firstdiff.py <on> <off>"""
import csv,math,sys
from collections import defaultdict
def load(n):
    d=defaultdict(dict)
    for r in csv.DictReader(open('play/run_%s/out/balls.csv'%n)):
        try: d[r['ball']][int(r['t_ms'])]=[float(r[k]) for k in('x','y','z','vx','vy','vz')]
        except (ValueError,TypeError): pass
    return d
for i in range(1,len(sys.argv),2):
    a,b=load(sys.argv[i]),load(sys.argv[i+1]); hit=[];n=0
    for q in a:
        if q not in b: continue
        n+=1; ts=sorted(set(a[q])&set(b[q])); f=next((t for t in ts if math.dist(a[q][t],b[q][t])>1e-3),None)
        if f is None: continue
        o=[]
        for dt in(20,100):
            t=f+dt
            o+= [math.dist(a[q][t][3:],b[q][t][3:])/18.53,math.dist(a[q][t][:3],b[q][t][:3])*.53975] if t in a[q] and t in b[q] else [None,None]
        sp=math.hypot(*a[q][f][3:])/18.53; hit.append((q,f-ts[0],sp,*o))
    print('%s vs %s: balls %d, path touched by the rule %d'%(sys.argv[i],sys.argv[i+1],n,len(hit)))
    for k,l in((3,'speed difference after 20 ms, m/s'),(4,'place after 20 ms, mm'),(6,'place after 100 ms, mm')):
        v=sorted(x[k] for x in hit if x[k] is not None)
        if v: print('   %-36s median %.4f  90%% %.4f  largest %.3f'%(l,v[len(v)//2],v[int(.9*len(v))],v[-1]))
    print('   largest:',[(x[0],'at %d ms'%x[1],'speed %.2f'%x[2],'dv %.3f'%x[3],'%.2f mm'%x[4]) for x in sorted((x for x in hit if x[3] is not None),key=lambda x:-x[3])[:5]])
