import numpy as np,pickle; import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt; import sys; sys.path.insert(0,'F:/Lopside/referee2'); from binned import load
import shutil
P=29.087; fig,ax=plt.subplots(6,1,figsize=(17,30)); j=0
for tag in ('46_2','46_3','45_3','32_4'):
    s,ccd=tag.split('_'); shutil.copy(f'F:/Lopside/referee2/lc_1722_{s}_{ccd}.pkl',f'F:/Lopside/referee2/lc_1722_{tag}.pkl') if 0 else None
    R=load(1722,tag,bin_h=.5); T=R[:,0]-2460000; m=20.44-2.5*np.log10(np.clip(R[:,1],.1,None))-R[:,3]; np.save(f'F:/Lopside/referee2/b_1722_{tag}.npy',R); print(tag,len(T),'scatter e/s %.2f'%np.median(R[:,2]*1),np.nanpercentile(m,[1,5,50,95,99]).round(2))
    a=ax[j]; a.plot(T,m,'k.',ms=4); a.set_ylim(np.nanpercentile(m,97)+.4,np.nanpercentile(m,1)-.2); a.set_title(tag); a.grid(alpha=.4); a.set_xticks(np.arange(np.floor(T[0]),T[-1]+1,.5)); a.tick_params(labelsize=6); j+=1
for tag in ('46_2','32_4'):
    R=np.load(f'F:/Lopside/referee2/b_1722_{tag}.npy'); T=R[:,0]-2460000; m=20.44-2.5*np.log10(np.clip(R[:,1],.1,None))-R[:,3]; p=(T*24/P)%1; a=ax[j]; h=T<np.median(T); y=m-np.nanmedian(m); a.plot(np.r_[p[h],p[h]+1],np.r_[y[h],y[h]],'b.'); a.plot(np.r_[p[~h],p[~h]+1],np.r_[y[~h],y[~h]],'r.'); a.set_ylim(1.4,-.6); a.set_xticks(np.arange(0,2.01,.05)); a.grid(alpha=.4); a.set_title(tag+' folded'); j+=1
plt.tight_layout(); plt.savefig('F:/Lopside/referee2/p8.png',dpi=55)
