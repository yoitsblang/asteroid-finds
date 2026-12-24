import sys; sys.path.insert(0,'F:/Lopside/referee2'); from binned import load; import numpy as np,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
fig,ax=plt.subplots(5,1,figsize=(18,20))
for a,(n,s) in zip(ax,((1365,70),(1365,71),(1365,90),(1365,91),(49938,68))):
    R=load(n,s); m=20.44-2.5*np.log10(np.clip(R[:,1],1,None))-R[:,3]; k=np.isfinite(m); c=np.polyfit(R[k,4],m[k],1 if s<90 else 1); y=m-np.polyval(c,R[:,4]); P=31.4655 if n==1365 else 25.105; a.plot(R[:,0]-2460000,y,'k.',ms=3); a.set_ylim(np.nanpercentile(y,99.7)+.1,np.nanpercentile(y,.3)-.1); a.set_title(f'{n} s{s} slope {c[0]:.3f} mag/deg   err {np.median(R[:,2]/R[:,1])*1.086:.3f} mag'); a.grid(alpha=.4); a.set_xticks(np.arange(np.floor(R[0,0]-2460000),R[-1,0]-2460000+1,1)); a.tick_params(labelsize=6)
plt.tight_layout(); plt.savefig('F:/Lopside/referee2/p1.png',dpi=70)
