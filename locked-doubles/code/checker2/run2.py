import sys; sys.path.insert(0,'F:/Lopside/referee2'); from phot import do; import numpy as np,pickle
for a,kw in (((49938,49,1,1),dict(Wd=1.0)),((49938,45,4,4),dict(Wd=1.0))):
    o=do(*a,**kw); pickle.dump(o,open('F:/Lopside/referee2/lc_%d_%d.pkl'%(a[0],a[1]),'wb')); k=np.isfinite(o['A'][:,2]); print(a,'good',k.sum(),'of',len(k),'t',o['t'][k][[0,-1]]-2459000,'median',np.nanmedian(o['A'],0).round(1),'centroid',np.nanmedian(o['C'][:,:2],0).round(3),'phase',o['al'][k][[0,-1]].round(1),'sky scatter',np.nanmedian(o['SK'][:,1]))
from binned import load; import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
fig,ax=plt.subplots(2,1,figsize=(18,9))
for a,s in zip(ax,(49,45)):
    R=load(49938,s); m=20.44-2.5*np.log10(np.clip(R[:,1],.1,None))-R[:,3]; a.plot(R[:,0]-2459000,m,'k.',ms=3); a.set_ylim(np.nanpercentile(m,92)+.6,np.nanpercentile(m,2)-.3); a.grid(alpha=.4); a.set_xticks(np.arange(np.floor(R[0,0]-2459000),R[-1,0]-2459000+1)); a.tick_params(labelsize=6); a.set_title(str(s))
plt.tight_layout(); plt.savefig('F:/Lopside/referee2/p3.png',dpi=65)
