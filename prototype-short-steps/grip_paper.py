"""Paper check of the grip spring after a slide (hard surfaces, one contact, 0.05 us steps). Rule A (today's solver, LhSolve::Finish st 2): spring + damper = the limit, so
the stretch relaxes, dx/dt = sig x - (E + k x) / c. Rule B (VerletStep): x = -E / k at once (the damper's share charged into the spring). Rule C (today's engine since 2026-12-10, friction_edge): sliding, mu N straight against the slip, no damper, the
stretch never raised; grips again where the slip reaches 0; slides again where the grip force reaches mu N. Slide impulse / m|v|, against the bench."""
import csv, math, sys
m,R=0.08,25*0.53975e-3; mt=2*m/7
Es=2500e6/(1-.35**2); G=2500e6/2/(1.35); Gs=G/(2-.35); gam=300355.; mu=.3; tanD=float(sys.argv[1]) if len(sys.argv)>1 else 0.05; sht=.4
kH=4/3*Es*math.sqrt(R); lossC=tanD*math.sqrt(1.5*kH*m)
idx={r['name']:r for r in csv.DictReader(open('C:/Pinball/VPX-Physics/runs/2026-11-01-roll-smooth/replay/index.csv'))}
def sim(h,rule,dt=5e-8):
    n=[float(h[k]) for k in('nx','ny','nz')]; v=[float(h[k]) for k in('vx','vy','vz')]; w=[float(h[k]) for k in('wx','wy','wz')]
    vn=-sum(a*b for a,b in zip(n,v)); vt=[v[i]+vn*n[i] for i in range(3)]
    r=[-R*a for a in n]; wr=[w[1]*r[2]-w[2]*r[1],w[2]*r[0]-w[0]*r[2],w[0]*r[1]-w[1]*r[0]]
    u=[vt[i]+wr[i] for i in range(3)]; u0=u[:]
    d,x,J,Jn,E=1e-12,[0.]*3,[0.]*3,0.,0.
    slip=True; W=0.
    while True:
        a=math.sqrt(R*d); fe=kH*d**1.5; N=max(0.,fe+(gam*a+lossC*d**.25)*vn)
        if d<=0 or (vn<0 and N<=0): break
        k=8*Gs*a; c=sht*math.sqrt(k*mt); sig=-.5*vn/d if vn>0 else 0.
        if rule=='C' and slip:
            ul=math.sqrt(sum(q*q for q in u)); T=[-mu*N*q/ul for q in u]; kx=k*math.sqrt(sum(q*q for q in x))
            if kx>mu*N: x=[q*mu*N/kx for q in x]
            un=[u[i]+T[i]/mt*dt for i in range(3)]
            if sum(p*q for p,q in zip(u,un))<=0: slip=False
            else:
                u=un; J=[J[i]+T[i]*dt for i in range(3)]; Jn+=N*dt; vn-=N/m*dt; d+=vn*dt
                if d<=0: break
                continue
        T=[-k*x[i]-c*u[i] for i in range(3)]; t=math.sqrt(sum(q*q for q in T)); s=t>mu*N
        if s: T=[q*mu*N/t for q in T]
        if rule=='C' and s: slip=True; continue
        for i in range(3):
            if not s: x[i]=(x[i]*(1+dt*sig/2)+dt*u[i])/(1-dt*sig/2)
            elif rule=='B': x[i]=-T[i]/k
            else:
                g=dt*(sig-k/c)/2; x[i]=(x[i]*(1+g)-dt*T[i]/c)/(1-g)
            u[i]+=T[i]/mt*dt; J[i]+=T[i]*dt
        Jn+=N*dt; vn-=N/m*dt; d+=vn*dt
        if d<=0: break
    sp=math.sqrt(sum(q*q for q in v)); return Jn/(m*sp),math.sqrt(sum(q*q for q in J))/(m*sp)
ref={'Hst0_1':(.2848,.3498),'Hst1_25':(.1764,.2205),'Hst2_17':(.3212,.3552),'Hst2_23':(.2743,.3073),'Hst2_33':(.3964,.4582),'Hst2_37':(.0296,.0360),'Hst3_5':(.1915,.2163),'Hgo1_44':(.2551,.2964),'Hgo5_28':(.1841,.2280)}
print('hit      bounce ref A | slide: reference  rule A | short steps  rule B | rule C (today)')
br={'Hst0_1':1.4272,'Hst1_25':1.4798,'Hst2_17':1.2159,'Hst2_23':1.0459,'Hst2_33':1.5766,'Hst2_37':.2098,'Hst3_5':.7355,'Hgo1_44':1.0675,'Hgo5_28':1.2243}
for h,(a,b) in ref.items():
    A,B,C=[sim(idx[h],q) for q in 'ABC']; print('%-8s %.3f %.3f | %.4f %.4f | %.4f %.4f | %.4f'%(h,br[h],A[0],a,A[1],b,B[1],C[1]))
