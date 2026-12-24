import sys; sys.path.insert(0,'F:/Lopside/referee2'); from phot import do; import numpy as np,pickle; from geom import pole,ang
L=[(1722,46,4,3),(1722,46,4,2),(1722,45,4,3),(1722,32,1,4)]
for a in L:
    o=do(*a,Wd=1.); pickle.dump(o,open('F:/Lopside/referee2/lc_%d_%d_%d.pkl'%(a[0],a[1],a[3]),'wb')); k=np.isfinite(o['A'][:,2]); i=np.where(k)[0]
    if len(i)==0: print(a,'none'); continue
    i=i[[0,len(i)//2,-1]]; print(a,'good',k.sum(),'t %.2f %.2f'%tuple(o['t'][k][[0,-1]]-2460000),'dt min %.2f'%(o['dt']*1440),'flux by ap',np.nanmedian(o['A'],0).round(1),'centroid',np.nanmedian(o['C'][:,:2],0).round(3),'phase',o['al'][i].round(1),'V',o['V'][i].round(2),'speed px/d %.0f'%(np.median(np.hypot(np.diff(o['x']),np.diff(o['y'])))/o['dt']))
    for pl in ((280,-60),(100,-60),(280,-40),(100,-40)):
        p=pole(*pl); x,y=ang(p,o['E'][i]),ang(p,o['S'][i]); print('   axis',pl,'B_obs',x[0].round(1),'B_sun',y[0].round(1),'Sun-obs longitude',((y[1]-x[1]+180)%360-180).round(2))
