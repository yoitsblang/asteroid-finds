from ref import *
import time
X=np.load('rows7.npy'); t0=time.time()
for n in np.unique(X[:,0]).astype(int):
    r=X[X[:,0]==n]; g=visits(r); D,U,y,V,t=prep(r); T=np.ptp(t); F=np.arange(1/700,1/.3,1/(3*T)); rng=np.random.default_rng(n); o=[]
    for _ in range(12):
        z=shuffle(y,g,rng); z=z-U@(U.T@z); c0=z@z; oe,oc,jp=scan(U,z,V,t,F,ell=False); S=peaks(U,z,V,t,D,F,oc,jp,T,m=5)
        if len(S)<2: continue
        left=(c0-S[0][0])/(len(y)-12); o.append((S[0][0]/c0,(S[0][0]-S[1][0])/max(left,1),left))
    o=np.array(o); print(n,'shuffled visits (%d): share of chi2 taken by best circle: median %.2f max %.2f | gap median %.1f max %.1f | left/dof min %.2f median %.2f | %.0f s'%(len(o),np.median(o[:,0]),o[:,0].max(),np.median(o[:,1]),o[:,1].max(),o[:,2].min(),np.median(o[:,2]),time.time()-t0),flush=True)
