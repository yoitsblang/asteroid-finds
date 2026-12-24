import sys; sys.path.insert(0,'F:/Lopside/referee2'); from phot import do; import numpy as np,pickle; from binned import load
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt; from geom import pole,ang
o=do(6674,91,1,3,Wd=.6); pickle.dump(o,open('F:/Lopside/referee2/lc_6674_91.pkl','wb')); k=np.isfinite(o['A'][:,2]); print('good',k.sum(),'t',o['t'][k][[0,-1]]-2460000,'median',np.nanmedian(o['A'],0).round(1),'centroid',np.nanmedian(o['C'][:,:2],0).round(3),'phase',o['al'][k][[0,-1]].round(1),'V',o['V'][k][[0,-1]].round(2))
p=pole(126,-74); i=np.where(k)[0][[0,k.sum()//2,-1]]; a,b=ang(p,o['E'][i]),ang(p,o['S'][i]); print('B_obs',a[0].round(1),'B_sun',b[0].round(1),'dlon',((b[1]-a[1]+180)%360-180).round(1))
P=36.565; R=load(6674,91,bin_h=.5); T=R[:,0]-2460000; m=20.44-2.5*np.log10(np.clip(R[:,1],.1,None))-R[:,3]; fig,ax=plt.subplots(3,1,figsize=(17,17))
ax[0].plot(T,m,'k.',ms=4); ax[0].set_ylim(np.nanpercentile(m,96)+.3,np.nanpercentile(m,1)-.2); ax[0].grid(alpha=.4); ax[0].set_xticks(np.arange(np.floor(T[0]),T[-1]+1,.5)); ax[0].tick_params(labelsize=6)
k=(m<np.nanpercentile(m,97)); c=np.polyfit(T[k],m[k],2); y=m-np.polyval(c,T); ph=(T*24/P)%1; h=T<np.median(T)
ax[1].plot(np.r_[ph[h],ph[h]+1],np.r_[y[h],y[h]],'b.'); ax[1].plot(np.r_[ph[~h],ph[~h]+1],np.r_[y[~h],y[~h]],'r.'); ax[1].set_ylim(1.4,-.6); ax[1].grid(alpha=.4); ax[1].set_xticks(np.arange(0,2.01,.05)); ax[1].tick_params(labelsize=7)
ax[2].plot(T,R[:,14]-R[:,12]*0,'g.',label='r=1 flux'); ax[2].plot(T,R[:,11]/50,'m.',label='background peak/50'); ax[2].plot(T,R[:,1],'k.',label='r=2'); ax[2].plot(T,R[:,9]*20,'c.',label='centroid x*20',ms=2); ax[2].plot(T,R[:,10]*20,'y.',label='cy*20',ms=2); ax[2].set_ylim(-30,120); ax[2].legend(); ax[2].grid(alpha=.4); ax[2].set_xticks(np.arange(np.floor(T[0]),T[-1]+1,1.))
plt.tight_layout(); plt.savefig('F:/Lopside/referee2/p5.png',dpi=65); print('err',np.median(1.086*R[:,2]/R[:,1]))
