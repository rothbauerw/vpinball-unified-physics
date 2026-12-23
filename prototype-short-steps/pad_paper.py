"""Paper check of RoundCostDesign 8.4 (spring + damper + rubbing pad, grip limit mg N, slide limit ms N), one ball on one flat hard surface (plastic; playfield values for the slides).
Velocity Verlet as the short stepper (force at the end with the predicted rate). made = E1 - E0 + losses of every step (0 = exact; > 0 = energy made)."""
import csv, math, sys
from collections import defaultdict
m,R,g=0.08,25*0.53975e-3,9.81; I=.4*m*R*R; mt=2*m/7
dot=lambda a,b:a[0]*b[0]+a[1]*b[1]+a[2]*b[2]
def cr(a,b): return [a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]]
class Law:
    def __init__(s,E,nu,gam,alpha,tand,mu,ratio):
        s.kH=4/3*E*1e6/(1-nu*nu)*math.sqrt(R); s.kt=8*E*1e6/2/(1+nu)/(2-nu); s.gam,s.al,s.lc=gam,alpha,tand*math.sqrt(1.5*s.kH*m); s.mg,s.ms=mu,mu*ratio
    def fe(s,d): return s.kH*d**1.5
    def cn(s,d): return (s.gam*math.sqrt(R*d) if s.gam else 1.5*s.al*s.fe(d))+s.lc*d**.25
def run(L,n,v,w,h,rule='pad',G=None,T=None,d0=0.,share=None,x0=None):
    """to separation, or for T seconds. returns dict"""
    v,w=v[:],w[:]; d=d0; x=x0[:] if x0 else [0.]*3; G=G or [0.]*3; slide=False
    J=[0.]*3; Jn=0.; made=mx=0.; t=0.; flips=0; pos=0.; pad=0.
    def force(d,v,w,x,slide,h):
        if d<=0: return [0.]*3,0.,0.,0.,[0.]*3,[0.]*3,False,0.
        vc=-dot(n,v); fe=L.fe(d); N=max(0.,fe+L.cn(d)*vc); k=L.kt*math.sqrt(R*d); c=.4*math.sqrt(k*mt)
        wr=cr(w,[-R*q for q in n]); u=[v[i]+vc*n[i]+wr[i] for i in range(3)]
        Tr=[k*x[i]+c*u[i] for i in range(3)]; q=math.sqrt(dot(Tr,Tr)); lim=(L.ms if slide else L.mg)*N; sl=q>lim
        F=[-a for a in Tr]
        if sl: F=[-a*L.ms*N/q for a in Tr]
        return F,N,k,c,u,Tr,sl,fe
    F0=force(d,v,w,x,False,h); slide=F0[6]
    vs=lambda d:.4*L.kH*max(d,0)**2.5
    while True:
        F,N,k,c,u,Tr,sl,fe=F0
        ac=[(F[i]+n[i]*N)/m+G[i] for i in range(3)]; M=cr([-R*q for q in n],F); aw=[q/I for q in M]
        E0=.5*m*dot(v,v)+.5*I*dot(w,w)+vs(d)+.5*k*dot(x,x)
        vh=[v[i]+.5*h*ac[i] for i in range(3)]; wh=[w[i]+.5*h*aw[i] for i in range(3)]
        hh=h; dn=d-h*dot(n,vh)
        vp=[v[i]+h*ac[i] for i in range(3)]; wp=[w[i]+h*aw[i] for i in range(3)]
        wr=cr(wh,[-R*q for q in n]); vn=dot(n,vh); um=[vh[i]-vn*n[i]+wr[i] for i in range(3)]
        k1=L.kt*math.sqrt(R*max(dn,0)); c1=.4*math.sqrt(k1*mt)
        # the stretch: gripping it takes the whole move; sliding it relaxes with c / k to the limit force (exact exponential over the step)
        gr=[x[i]+h*um[i] for i in range(3)]
        lossP=0.
        if dn<=0: x1=[0.]*3; 
        else:
            if k1>k>0: f=k/k1; gr=[q*f for q in gr]      # a growing patch holds the force (today's patch rule)
            x1=gr
        F1=force(dn,vp,wp,x1,slide,h)
        if F1[6] and dn>0:
            N1,Tr1=F1[1],F1[5]; q=math.sqrt(dot(Tr1,Tr1)); 
            if rule=='instant': x1=[a*L.ms*N1/q/k1 for a in Tr1]
            else:
                tgt=[a*L.ms*N1/q/k1 for a in Tr1]; e=math.exp(-h*k1/c1); xs=[x[i]*(k/k1 if k1>k>0 else 1.) for i in range(3)]
                x1=[tgt[i]+(xs[i]-tgt[i])*e for i in range(3)]
            F1=(F1[0],N1,k1,c1,F1[4],F1[5],True,F1[7])
        if F1[6]!=slide: flips+=1
        slide=F1[6]
        ac1=[(F1[0][i]+n[i]*F1[1])/m+G[i] for i in range(3)]; aw1=[q/I for q in cr([-R*q for q in n],F1[0])]
        v1=[vh[i]+.5*h*ac1[i] for i in range(3)]; w1=[wh[i]+.5*h*aw1[i] for i in range(3)]
        # losses by the law: normal damper; tangential: the ball's work into the contact less the stored change must be >= 0 (pad + damper)
        dd=dn-d; lN=.5*((N-fe)+(F1[1]-F1[7]))*dd
        wT=-.5*h*(dot(F,um)+dot(F1[0],um)); st=.5*k1*dot(x1,x1)-.5*k*dot(x,x); lT=wT-st
        E1=.5*m*dot(v1,v1)+.5*I*dot(w1,w1)+vs(dn)+.5*k1*dot(x1,x1); wG=m*h*dot(G,vh)
        pad+=lT
        bal=E1-E0-wG+lN+lT; made+=bal
        for i in range(3): J[i]+=.5*h*(F[i]+F1[0][i])
        Jn+=.5*h*(N+F1[1]); pos+=h*math.sqrt(dot(um,um)); mx=max(mx,-lT)
        x,v,w,d,F0=x1,v1,w1,dn,F1; t+=h
        if T is None and d<=0: break
        if T is not None and t>=T: break
        if t>.05 and T is None: break
    return dict(J=J,Jn=Jn,made=made,lossT=pad,neg=mx,flips=flips,v=v,w=w,t=t,d=d,x=x,u=F0[4],E=.5*m*dot(v,v)+.5*I*dot(w,w))
if __name__=='__main__':
    P=lambda r:Law(2500,.35,300355.,0,.05,.3,r)
    idx=[r for r in csv.DictReader(open('C:/Pinball/VPX-Physics/runs/2026-11-01-roll-smooth/replay/index.csv')) if r['class'] in('ramp','wall') and float(r['vn'] or 0)>.05 and r['nx']]
    print('HITS: %d ramp and wall hits of the bench; slide impulse vs a 0.05 us run; made energy; uJ'%len(idx))
    ref={}
    for ratio in (1.,.8):
      for rule,h in (('pad',5e-8*4),('pad',1e-5),('instant',2e-7),('instant',1e-5)):
        L=P(ratio); e=[];mk=[];ls=[];nf=0
        for r in idx[::3]:
            n=[float(r[k]) for k in('nx','ny','nz')]; q=math.sqrt(dot(n,n)); n=[a/q for a in n]; v=[float(r[k]) for k in('vx','vy','vz')]; w=[float(r[k]) for k in('wx','wy','wz')]
            o=run(L,n,v,w,h,rule); sp=math.sqrt(dot(v,v)); key=(ratio,rule,r['name'])
            if h<1e-6: ref[key]=o['J']
            b=ref[(ratio,rule,r['name'])]; e.append(math.dist(o['J'],b)/(m*sp)); mk.append(o['made']*1e6); ls.append(o['lossT']*1e6); nf=max(nf,o['flips'])
        print('  ratio %.1f %-8s h %5.2f us | slide off its fine run: mean %.4f max %.4f | made mean %.3f max %.3f | sideways loss min %.3f | grip/slide changes max %d'%(ratio,rule,h*1e6,sum(e)/len(e),max(e),sum(mk)/len(mk),max(mk),min(ls),nf))
