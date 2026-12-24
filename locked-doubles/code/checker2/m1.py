import sys; sys.path.insert(0,'F:/Lopside/referee2'); from phot import do; import numpy as np,pickle; from binned import load; from geom import pole,ang
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
fig,ax=plt.subplots(4,1,figsize=(17,20)); P=22.383
for j,(a,Wd) in enumerate((((9670,35,1,3),1.0),((9670,99,1,3),1.2))):
    o=do(*a,Wd=Wd); pickle.dump(o,open('F:/Lopside/referee2/lc_%d_%d.pkl'%a[:2],'wb')); k=np.isfinite(o['A'][:,2]); i=np.where(k)[0][[0,k.sum()//2,-1]]; print(a[:2],'good',k.sum(),'t',(o['t'][k][[0,-1]]-2460000).round(2),'median',np.nanmedian(o['A'],0).round(1),'centroid',np.nanmedian(o['C'][:,:2],0).round(3),'phase',o['al'][i].round(1))
    for pl in ((248,-20),(64,-43)): p=pole(*pl); x,y=ang(p,o['E'][i]),ang(p,o['S'][i]); print('   pole',pl,'B_obs',x[0].round(1),'B_sun',y[0].round(1),'dlon',((y[1]-x[1]+180)%360-180).round(1))
    R=load(9670,a[1],bin_h=1/3. if j else .34); T=R[:,0]-2460000; m=20.44-2.5*np.log10(np.clip(R[:,1],.1,None))-R[:,3]; b=ax[2*j]; b.plot(T,m,'k.',ms=4); b.set_ylim(np.nanpercentile(m,94)+.5,np.nanpercentile(m,2)-.3); b.grid(alpha=.4); b.set_xticks(np.arange(np.floor(T[0]),T[-1]+1,.5)); b.tick_params(labelsize=6); b.set_title(str(a)); b=ax[2*j+1]; ph=(T*24/P)%1; h=T<np.median(T); y=m-np.nanmedian(m); b.plot(np.r_[ph[h],ph[h]+1],np.r_[y[h],y[h]],'b.'); b.plot(np.r_[ph[~h],ph[~h]+1],np.r_[y[~h],y[~h]],'r.'); b.set_ylim(1.5,-.7); b.grid(alpha=.4); b.set_xticks(np.arange(0,2.01,.05)); b.tick_params(labelsize=6)
plt.tight_layout(); plt.savefig('F:/Lopside/referee2/p7.png',dpi=60)
