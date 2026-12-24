"""what a partly resolved pair does: centre of a Gaussian line-spread-function fit (FWHM ~100 mas along scan) instead of the light centre"""
from ref import *
import time
t0=time.time(); o=np.load('F:/Moons/jit.npy'); n=o[:,0].astype(int); c=o[:,2]/(o[:,1]-7); w=(o[:,5]>1.7)&(o[:,5]<4.2)&(o[:,3]<20)&(o[:,3]>3)&(o[:,4]<18)&(c<1.15)&(o[:,1]>35); rng=np.random.default_rng(14); ks=[int(k) for k in rng.choice(n[w],110,replace=False)]; R=load(ks); SG=43.; out=[]
xg=np.linspace(-900,900,3601)
def meas(x1,x2,L):  # matched filter: maximum of flux-weighted Gaussians of width sqrt2*SG; nearest maximum to the global one
    k=1/(4*SG**2); m=(1-L)*x1+L*x2; best=None
    for x0 in (x1,x2,m):
        x=x0
        for _ in range(60): a=(1-L)*np.exp(-k*(x-x1)**2); b=L*np.exp(-k*(x-x2)**2); x=(a*x1+b*x2)/(a+b)
        v=(1-L)*np.exp(-k*(x-x1)**2)+L*np.exp(-k*(x-x2)**2)
        if best is None: best,bx=v,x
        else: u=v>best+1e-9; bx=np.where(u,x,bx); best=np.where(u,v,best)
    return bx
for n_ in ks:
    if time.time()-t0>98: break
    r=R[n_]; D,U,y,V,t=prep(r,'his'); T=np.ptp(t); s=np.linalg.norm(V,axis=1); mk=r[:,4]; sc=np.linalg.norm(r[:,19:22]*mk[:,None],axis=1)/s  # s in mas
    P=np.exp(rng.uniform(np.log(3),np.log(60))); q=rng.uniform(.25,1); d1=D/np.sqrt(1+q*q); a=(6.674e-11*2e12*np.pi/6*d1**3*(1+q**3)*(P*86400)**2/39.478)**(1/3)/1e3; L=q*q/(1+q*q); M=q**3/(1+q**3); p=PO[rng.integers(500)]; e1,e2=frame(p); ph=2*np.pi*(t/P+rng.random()); al=((r[:,19:22]*mk[:,None])@e1)*np.cos(ph)*a+((r[:,19:22]*mk[:,None])@e2)*np.sin(ph)*a
    x1,x2=-M*al,(1-M)*al; z=y+meas(x1,x2,L)/sc; z=z-U@(U.T@z); c0=z@z; F=np.arange(1/700,1/.3,1/(3*T)); _,oc,jp=scan(U,z,V,t,F,ell=False); S=peaks(U,z,V,t,D,F,oc,jp,T,m=8,lim=1.5); SA=peaks(U,z,V,t,D,F,oc,jp,T,m=3,lim=99)
    if not S: continue
    left=(c0-S[0][0])/(len(y)-12); gap=(S[0][0]-(S[1][0] if len(S)>1 else 0))/max(left,1); sep=np.median(a*mk); out.append((sep,P,q,c0/(len(y)-7),S[0][1],gap,left,abs(1/P-1/S[0][1])*T<1.2,abs(1/P-1/SA[0][1])*T<1.2,SA[0][2]/max((L-M)*a,1e-9),SA[0][3]))
o=np.array(out); np.save('resolved2.npy',o)
for lo,hi in ((0,60),(60,100),(100,150),(150,400)):
    m=(o[:,0]>=lo)&(o[:,0]<hi)&(o[:,3]>1.8)
    if m.any(): g=m&(o[:,5]>12); print('separation %d-%d mas, jitter over 1.8: %d | period right %d | gap over 12: %d, of these right %d | fits after circle (left<1.5): %d | with the radius limit removed right %d, radius/greatest median %.2f max %.2f'%(lo,hi,m.sum(),o[m,7].sum(),g.sum(),o[g,7].sum(),(o[m,6]<1.5).sum(),o[m,8].sum(),np.median(o[m,10]),o[m,10].max()))
g=(o[:,5]>12)&(o[:,7]==0); print('wrong with gap over 12:',np.round(o[g],2)); print(len(o),'done %.0f s'%(time.time()-t0))
