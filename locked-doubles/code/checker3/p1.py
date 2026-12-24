"""own photometry + overview plot. p1.py n s cam ccd P [Wd]"""
import sys; sys.path.insert(0,'F:/Lopside/referee3'); from phot3 import do; import numpy as np,pickle; import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
n,s,cam,ccd=(int(v) for v in sys.argv[1:5]); P=float(sys.argv[5]); Wd=float(sys.argv[6]) if len(sys.argv)>6 else 1.
o=do(n,s,cam,ccd,Wd=Wd); pickle.dump(o,open(f'F:/Lopside/referee3/lc_{n}_{s}.pkl','wb')); k=np.isfinite(o['A'][:,2]); T=o['t']-2460000; sp=np.median(np.hypot(np.diff(o['x']),np.diff(o['y'])))/o['dt']
sn=[np.nanmedian(o['A'][:,j])/(np.nanmedian(abs(np.diff(o['A'][k,j])))/.6745/2**.5) for j in range(6)]
print(n,s,'good',k.sum(),'t %.2f %.2f'%tuple(T[k][[0,-1]]),'dt %.1f min'%(o['dt']*1440),'flux',np.nanmedian(o['A'],0).round(1),'S/N per frame by aperture',np.round(sn,1),'centroid',np.nanmedian(o['C'][:,:2],0).round(2),'phase %.1f..%.1f'%tuple(o['al'][k][[0,-1]]),'V %.1f'%np.nanmedian(o['V'][k]),'px/day %.0f'%sp)
nb=max(1,int(.5/24/o['dt'])); F=o['A'][:,1]*10**(.4*(o['red']-np.nanmedian(o['red'][k]))); i=np.where(k)[0]; m=len(i)//nb*nb; tb=T[i[:m]].reshape(-1,nb).mean(1); fb=np.median(F[i[:m]].reshape(-1,nb),1); fb/=np.median(fb)
fig,ax=plt.subplots(3,1,figsize=(17,15)); a=ax[0]; a.plot(tb,fb,'k.',ms=4); a.set_ylim(-.2,2.2); a.set_xticks(np.arange(np.floor(tb[0]),tb[-1]+1,.5 if np.ptp(tb)>12 else .25)); a.grid(alpha=.4); a.tick_params(labelsize=6,rotation=90); a.set_title(f'{n} s{s} r=1.5'); bg=np.median(o['C'][i[:m],2].reshape(-1,nb),1); ax[1].plot(tb,bg,'r.',ms=3); ax[1].set_title('star background in aperture'); p=(tb*24/P)%1; h=tb<np.median(tb); a=ax[2]
for q,c in ((h,'b'),(~h,'r')): a.plot(np.r_[p[q],p[q]+1],np.r_[fb[q],fb[q]],c+'.')
a.set_ylim(0,2); a.grid(alpha=.4); a.set_xticks(np.arange(0,2.01,.05)); a.tick_params(labelsize=6); plt.tight_layout(); plt.savefig(f'F:/Lopside/referee3/q_{n}_{s}.png',dpi=50)
