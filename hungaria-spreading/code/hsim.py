"""How good a clock is distance / speed? Simulated families of true age T: push = k*cos(obliquity)/D, spin axes stay, or are thrown anew now and then (collisions, YORP), or creep to the ends (YORP); starting spread by the ejection. Slope of today's speed against distance, times T: 1 = exact."""
import numpy as np
rng=np.random.default_rng(1); N=40000; D=rng.uniform(.8,2.5,N)**1; T=200.; k=3.0e-4
def run(tau=None,creep=None,v0=0.,dt=1.):
    c=rng.uniform(-1,1,N); x=v0/D*rng.normal(0,1,N)          # ejection: spread v0 AU at 1 km
    for t in np.arange(0,T,dt):
        if creep: ob=np.arccos(c); ob+=creep/D**2*dt*(-np.sin(2*ob)); c=np.cos(ob)
        x+=k/D*np.sqrt(2.5/1.944)*c*dt
        if tau: j=rng.random(N)<dt/(tau*D); c[j]=rng.uniform(-1,1,j.sum())
    v=k/D*np.sqrt(2.5/1.944)*c; w=abs(x)<.08; X=x[w]; V=v[w]; s=((X-X.mean())*(V-V.mean())).sum()/((X-X.mean())**2).sum(); return s*T,x.std()
print('axes never change                          : true age / measured age %.2f'%run()[0])
for v0 in (.003,.006,.012): r=run(v0=v0); print('start spread %.3f AU at 1 km                : %.2f'%(v0,r[0]))
for tau in (1000,400,200,100): r=run(tau=tau,v0=.004); print('new axis every %4d My (x D), start .004     : %.2f'%(tau,r[0]))
for cr in (.002,.005,.02,.05): r=run(creep=cr,v0=.004); print('axes creep to the ends, rate %.3f, start .004: %.2f'%(cr,r[0]))
for cr,tau in ((.02,400),(.05,200)): r=run(creep=cr,tau=tau,v0=.004); print('both (%.2f, %d)                              : %.2f'%(cr,tau,r[0]))
