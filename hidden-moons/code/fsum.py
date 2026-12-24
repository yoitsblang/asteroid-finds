import numpy as np,glob
o=np.concatenate([np.load(f) for f in sorted(glob.glob('fake_*.npy'))]); k,N,c,P,u,ec,Pm,left,gap,rr,cosp,dph=o.T; ok=(abs(Pm/P-1)<.01)|(dph<1.); print(len(o),'fakes; right',ok.sum())
for nm,s in (('all',c>0),('jitter over 2.5',c>2.5)):
    for a,b in ((-1,6),(6,12),(12,20),(20,40),(40,1e9)):
        for lf in ((0,1.5),(1.5,99)): w=s&(gap>=a)&(gap<b)&(left>=lf[0])&(left<lf[1]); print(nm,'gap %g-%g left %s: %d, right %d (%.0f%%)'%(a,b,lf,w.sum(),(ok&w).sum(),100*ok[w].mean() if w.sum() else 0),end=' | ')
    print()
w=(c>2.5)&(gap>12)&(left<1.5)&ok; print('radius found / true: median %.2f, 16-84%% %.2f to %.2f; pole angle: median cos %.2f, share within 30 deg %.2f, mirrored %.2f'%(np.median(rr[w]),*np.percentile(rr[w],[16,84]),np.median(cosp[w]),(cosp[w]>.866).mean(),(cosp[w]<-.5).mean()))
for e in (0,.3): w=(c>2.5)&(ec==e); print('ecc',e,w.sum(),'right',(ok&w).sum(),'gap over 12 and right',(ok&w&(gap>12)).sum(),'of',(w&(gap>12)).sum())
for a,b in ((.6,1.5),(1.5,5),(5,15),(15,60)): w=(P>=a)&(P<b); print('P %g-%g: %d, jitter over 2.5: %d, right %d, gap>12: %d right %d'%(a,b,w.sum(),(w&(c>2.5)).sum(),(w&(c>2.5)&ok).sum(),(w&(gap>12)).sum(),(w&(gap>12)&ok).sum()))
