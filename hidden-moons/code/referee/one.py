from ref import *
import time
ns=[6905,6364,1363,1497,16941,3626,1399]; R=load(ns); np.save('rows7.npy',np.concatenate(list(R.values())))
for n in ns:
    t0=time.time(); r=R[n]; g=visits(r); 
    for noise in ('mine',):
        D,U,y,V,t=prep(r,noise); T=np.ptp(t); F=np.arange(1/700,1/.3,1/(4*T)); oe,oc,jp=scan(U,y,V,t,F); c0=y@y; S=peaks(U,y,V,t,D,F,oc,jp,T); je=np.argsort(-oe); e1=je[0]; far=[j for j in je[:4000] if abs(F[j]-F[e1])*T>1][0]
        left=(c0-S[0][0])/(len(y)-12); print('%d D %.1f N %d visits %d noise %s chi0/dof %.2f | circle best P %.4f d takes %.0f of %.0f left/dof %.2f R %.2f km (%.2f of greatest) next: %s | ellipse best %.4f d (%.0f) next %.4f d (%.0f) | %.0fs'%(n,D,len(y),g[-1]+1,noise,c0/(len(y)-7),S[0][1],S[0][0],c0,left,S[0][2],S[0][3],' '.join('%.3f:%.0f'%(x[1],x[0]) for x in S[1:4]),1/F[e1],oe[e1],1/F[far],oe[far],time.time()-t0),flush=True)
