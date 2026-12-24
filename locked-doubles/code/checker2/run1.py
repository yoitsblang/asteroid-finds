import sys; sys.path.insert(0,'F:/Lopside/referee2'); from phot import do; import numpy as np,pickle
for a,kw in (((1365,70,4,4),dict(Wd=12.)),((1365,71,2,3),dict(Wd=1.0)),((49938,68,1,4),dict(Wd=.6))):
    o=do(*a,**kw); pickle.dump(o,open('F:/Lopside/referee2/lc_%d_%d.pkl'%(a[0],a[1]),'wb')); k=np.isfinite(o['A'][:,2]); print(a,'good',k.sum(),'of',len(k),'median',np.nanmedian(o['A'],0).round(1),'centroid',np.nanmedian(o['C'][:,:2],0).round(3),'phase',o['al'][k][[0,-1]].round(1),'sky scatter',np.nanmedian(o['SK'][:,1]))
