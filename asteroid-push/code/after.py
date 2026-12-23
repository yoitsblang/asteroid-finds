"""After opening Test B: how does the push depend on the spin angle, the size, the kind of asteroid, families. Reads comb.npy."""
from spintest import *; import json
rng=np.random.default_rng(5); v,s=T[:,SRC['ground']],T[:,SRC['ground']+1]
def p(nm,w,m=None): K,e,n,f=fit(v,s,G*co if m is None else m,ok&w,300,rng); print('  %-34s %6d asteroids  K2 = %+.2f +- %.2f e-4  (%.1f errors)'%(nm,n,K*1e4,e*1e4,K/e)); return K,e
print('size'); [p('%g-%g km'%(l,h),(D>=l)&(D<h)) for l,h in ((0,2),(2,3.5),(3.5,5),(5,8),(8,30))]
print('distance from the Sun'); [p('%.2f-%.2f AU'%(l,h),(a>=l)&(a<h)) for l,h in ((2,2.5),(2.5,2.82),(2.82,3.5))]
print('spin side'); p('forward only',co>0); p('backward only',co<0); p('steep axes (over 45 deg)',abs(co)>.71); p('lying axes (under 30 deg)',abs(co)<.5)
print('albedo'); A_=P[:,6]; p('dark (under 0.1)',A_<.1); p('bright (0.1 to 0.35)',(A_>=.1)&(A_<.35)); p('very bright (over 0.35)',A_>=.35)
F=set(np.load('members_first.npy')[:,0].astype(int)); L=np.array([int(n) in F for n in T[:,0]]); print('families'); p('listed in a family',L); p('not in any family',~L)
print('law in size: v*D^p, best exponent'); 
for q in (0,.5,1,1.5,2): m=co*D**-q*np.sqrt(2.5/a); K,e,n,f=fit(v,s,m,ok); print('   1/D^%.1f: %.1f errors'%(q,K/e))
print('push by spin angle (mean of v*D/sqrt(2.5/a), zone and brightness trends removed)')
w=ok&np.isfinite(v)&(abs(v/s)<5); 
for l,h in zip(np.arange(-1,1,.25),np.arange(-.75,1.01,.25)): q=w&(co>=l)&(co<h); W=(G/s)**2; y=(v/G)[q]; ww=W[q]; print('   cos %.2f to %.2f: %+.2f +- %.2f e-4  (%d)'%(l,h,(ww*y).sum()/ww.sum()*1e4,1e4/np.sqrt(ww.sum()),q.sum()))
z=v/s; i=np.argsort(-abs(z)*ok); print('largest single values:',[(int(T[k,0]),'%.1f km'%D[k],'v %.1e'%v[k],'%.1f errors'%z[k],'cos %.2f'%co[k],'expected %.1e'%(2.5e-4*G[k]*co[k])) for k in i[:15]])
