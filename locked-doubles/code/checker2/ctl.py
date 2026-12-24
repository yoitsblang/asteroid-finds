import sys; sys.path.insert(0,'F:/Lopside/referee2'); from phot import do; from fold import W,clean; import numpy as np
for (n,s,cam,ccd),P,Wd,c0 in (((1365,71,2,3),31.4655,1.0,(.316,.816)),((1365,70,4,4),31.4655,12.,(.3275,.828)),((6674,91,1,3),36.565,.6,(.343,.846)),((49938,68,1,4),25.105,.6,(.34,.844))):
    R,*_=clean(n,s); ph=((R[:,0]-2460000)*24/P)%1; ind=np.minimum(abs(ph-c0[0]),abs(ph-c0[1]))<.015; print(n,s,'centroid in drop %.3f %.3f (+-%.3f) outside %.3f %.3f'%(np.median(R[ind,11]),np.median(R[ind,12]),R[ind,11].std()/ind.sum()**.5,np.median(R[~ind,11]),np.median(R[~ind,12])),'local sky in/out %.2f %.2f'%(np.median(R[ind,14]),np.median(R[~ind,14])),'star background under aperture in/out %.0f %.0f'%(np.median(R[ind,13]),np.median(R[~ind,13])))
    if s==70: continue
    for dx,dy in ((0,0),(7,0),(-7,0),(0,7)):
        try: o=do(n,s,cam,ccd,dx,dy,Wd=Wd,rin=5. if (dx,dy)==(0,0) else 12.)
        except Exception as e: print(e); continue
        T=o['t']-2460000; k=np.isfinite(o['A'][:,2]); g=np.zeros(len(T),bool)
        for a,b in W[(n,s)]: g|=(T>a)&(T<b)
        k&=g; f=o['A'][k,2]; p=(T[k]*24/P)%1; m=np.median(f); q=abs(f-m)<6*1.48*np.median(abs(f-m)); f,p=f[q],p[q]
        if len(f)<200: print('   offset',dx,dy,'too few'); continue
        ind=np.minimum(abs(p-c0[0]),abs(p-c0[1]))<.02; print('   offset',(dx,dy),'n',len(f),'median flux %.2f, in drop %.2f, outside %.2f (+- %.2f)'%(np.median(f),f[ind].mean(),f[~ind].mean(),f[ind].std()/ind.sum()**.5))
