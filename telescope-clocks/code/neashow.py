import numpy as np
from neaclock import ST
R=np.load('clock/nea.npy'); yr=2000+(R[:,2]-2451545)/365.25; sp=np.hypot(R[:,5],R[:,6]); al=(R[:,3]*R[:,5]+R[:,4]*R[:,6])/sp; cr=(R[:,3]*R[:,6]-R[:,4]*R[:,5])/sp; dt=-al/sp   # seconds; same sign as in the slow test
nt=np.floor(R[:,2]-.0); 
def show(w,t):
    # one value per asteroid and night, weighted median over nights moving faster than 0.05 arcsec a second
    q=[]; 
    for n,k in set(zip(R[w,0],nt[w])):
        z=w&(R[:,0]==n)&(nt==k); q.append([np.median(dt[z]),np.median(sp[z]),np.median(al[z]),np.median(cr[z])])
    if len(q)<3: return
    q=np.array(q); m=np.median(q[:,0]); print('%-34s nights %4d  asteroids %3d  clock median %+7.2f s  middle half %+.2f to %+.2f  (error %.2f)  offset along %+.2f  across %+.2f arcsec, speed %.3f'%(t,len(q),len(set(R[w,0])),m,*np.percentile(q[:,0],[25,75]),1.253*1.483*np.median(abs(q[:,0]-m))/np.sqrt(len(q)),np.median(q[:,2]),np.median(q[:,3]),np.median(q[:,1])))
f=.05; ch=2020+365/366
for i,s in enumerate(ST):
    w=(R[:,1]==i)&(sp>f)
    if s=='I41': show(w&(yr<ch-.01),'I41 to 21 Dec 2020'); show(w&(yr>ch-.01),'I41 from 30 Dec 2020'); show((R[:,1]==i)&(sp>.2)&(yr<ch-.01),'I41 to 2020, over 0.2 arcsec/s')
    else: show(w&(yr<ch),s+' to 2020'); show(w&(yr>=ch),s+' from 2021')
