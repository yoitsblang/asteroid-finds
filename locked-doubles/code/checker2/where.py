import sys; sys.dont_write_bytecode=True; sys.path.insert(0,'F:/AsteroidPairs/tess'); from tessast import Cube,horizons; import numpy as np
n=49938
for s in (45,49):
    E=None
    for cam in range(1,5):
        for ccd in range(1,5):
            c=Cube(s,cam,ccd); g=np.isfinite(c.t0)&(c.t0>0); 
            if E is None: a=c.t0[g]+2457000; E=horizons(n,a[0],a[-1],'6h')
            x,y=c.px(E[1],E[2]); 
            # guard: direction near CRVAL
            w=c.w; sep=np.degrees(np.arccos(np.clip(np.sin(np.radians(E[2]))*np.sin(np.radians(w['CRVAL2']))+np.cos(np.radians(E[2]))*np.cos(np.radians(w['CRVAL2']))*np.cos(np.radians(E[1]-w['CRVAL1'])),-1,1))); k=(x>8)&(x<c.nc-9)&(y>8)&(y<c.nr-9)&(sep<12)
            if k.any(): print(s,cam,ccd,k.sum()/4,'days','x',x[k][[0,-1]].round(),'y',y[k][[0,-1]].round(),'V',np.nanmedian(E[3][k]),'frames',c.nf)
