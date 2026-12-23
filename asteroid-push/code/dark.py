"""Test C: single asteroids with a push that is too strong. dark.py [open]. Without 'open' only counts."""
import numpy as np,sys
T=np.load('combm.npy'); N=np.load('normal.npy'); T=T[np.unique(T[:,0],return_index=True)[1]]; N=N[np.unique(N[:,0],return_index=True)[1]]; N=N[np.isin(N[:,0],T[:,0])]; assert (T[:,0]==N[:,0]).all(); a=T[:,1]; Hm=np.load('Hmag.npy'); hd=dict(zip(Hm[:,0].astype(int),Hm[:,1])); H=np.array([hd.get(int(n),g-3.3) for n,g in zip(T[:,0],T[:,2])]); D=1329/np.sqrt(np.where(a<2.5,.2,np.where(a<2.82,.14,.09)))*10**(-H/5); K=T[:,3]*0+1
k=2/a**2/(0.01720209895/a**1.5)*365.25e6   # A2 (AU/d2) -> AU/Myr
belt=(a>2)&(a<3.5)&(N[:,4]>1.67); z=lambda j:T[:,j]/T[:,j+1]
old,new,gr,rad,nor=z(8),z(10),z(12),z(18),z(20); lim=2*6e-4/D
c=belt&(abs(gr)>5)&(abs(old)>2.5)&(abs(new)>2.5)&(old*new>0); C=c&(abs(T[:,12])>lim)
print(belt.sum(),'main-belt asteroids; error of the push, median %.1e AU/d2 (5%%-95%%: %.1e to %.1e)'%tuple(np.nanpercentile((T[:,13]/k)[belt],[50,5,95])),'out of plane %.1e, radial %.1e'%(np.nanmedian((T[:,21]/k)[belt]),np.nanmedian((T[:,19]/k)[belt])))
for nm,q in (('along',gr),('radial',rad),('out of plane',nor)): print('  %-13s over 4, 5, 6, 8 errors:'%nm,[int((belt&(abs(q)>x)).sum()) for x in (4,5,6,8)])
print('candidates after the old/new rule:',c.sum(),'; stronger than sunlight can do:',C.sum())
if 'open' in sys.argv:
    for t,w in (('along the path',belt&(abs(gr)>5)),('out of plane',belt&(abs(nor)>5)),('radial',belt&(abs(rad)>5))):
        print('==',t)
        for i in np.nonzero(w)[0]: print('%7d a %.3f D %.1f G %.1f | old %+.1f new %+.1f all ground %+.1f errors | push %+.1e AU/d2 = %+.1e AU/Myr (sunlight at most %.1e) | radial %+.1f normal %+.1f | nights %d %d %s'%(T[i,0],a[i],D[i],T[i,2],old[i],new[i],gr[i],(T[i,12]/k[i]),T[i,12],lim[i]/2,rad[i],nor[i],T[i,22],T[i,23],'CANDIDATE' if C[i] else 'rule passed' if c[i] else ''))
