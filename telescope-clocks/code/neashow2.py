import numpy as np
from neaclock2 import ST
R=np.load('clock/nea2.npy'); yr=2000+(R[:,2]-2451545)/365.25; sp=np.hypot(R[:,5],R[:,6]); al=(R[:,3]*R[:,5]+R[:,4]*R[:,6])/sp; cr=(R[:,3]*R[:,6]-R[:,4]*R[:,5])/sp; dt=-al/sp; nt=np.floor(R[:,2])
def show(w,t):
    q=[]
    for n,k in sorted(set(zip(R[w,0],nt[w]))): z=w&(R[:,0]==n)&(nt==k); q.append([np.median(dt[z]),np.median(sp[z]),np.median(al[z]),np.median(cr[z]),k,n])
    if len(q)<2: print(t,len(q)); return
    q=np.array(q); m=np.median(q[:,0]); print('%-28s nights %4d asteroids %3d clock median %+7.2f s middle half %+.2f to %+.2f (error %.2f) along %+.2f across %+.2f arcsec speed %.3f'%(t,len(q),len(set(R[w,0])),m,*np.percentile(q[:,0],[25,75]),1.253*1.483*np.median(abs(q[:,0]-m))/np.sqrt(len(q)),np.median(q[:,2]),np.median(q[:,3]),np.median(q[:,1]))); return q
for i,s in enumerate(ST):
    for lo,hi in ((.03,.05),(.05,.2),(.2,9)): show((R[:,1]==i)&(sp>=lo)&(sp<hi),'%s speed %.2f-%.2f'%(s,lo,hi))
i=ST.index('327'); q=show((R[:,1]==i)&(sp>.03),'327'); 
if q is not None:
    for r in q[np.argsort(q[:,4])]: print('   %.2f clock %+.1f (asteroid %d, %.3f arcsec/s)'%(2000+(r[4]-2451545)/365.25,r[0],r[5],r[1]))
