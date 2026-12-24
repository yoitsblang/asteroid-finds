from com import *
L=dict(np.load('lists.npz')); rng=np.random.default_rng(5); alb=lambda d:1329**2/d**2*10**(-.4*H)
occs=[[d for d,e,m,b,_ in K.get(i,[]) if d and m=='OCC'] for i in n]; oc=np.array([np.median(x) if x else np.nan for x in occs])
IR=np.array([np.median([d for d,e,m,b,_ in K.get(i,[]) if d and m in ('NEATM','STM','TPM')] or [np.nan]) for i in n])
same=np.array([any(abs(d/D[j]-1)<.004 for d in x) for j,x in enumerate(occs)]); irs=np.array([any(abs(d/D[j]-1)<.004 for d,e,m,b,_ in K.get(i,[]) if d and m in ('NEATM','STM','TPM')) for j,i in enumerate(n)])
w=belt&np.isfinite(oc)&(al<.04); print('dark with OCC',w.sum(),'listed size equals one of the OCC sizes (0.4%)',same[w].sum(),' equals an infrared size',irs[w].sum(),' equals OCC but no IR',(same&~irs)[w].sum()); w2=belt&(al<.04)&np.isfinite(IR); print('all dark',w2.sum(),'listed equals IR value',irs[w2].sum())
print('dark (table<.04)+OCC: q occ %s | table %s | IR median %s ; IR/occ mean %.3f'%(f(Q(w,oc)),f(Q(w)),f(Q(w,IR)),np.exp(np.nanmean(np.log(IR/oc)[w]))))
for lo,hi in ((0,.03),(.03,.035),(.035,.04)):
    v=w&(al>=lo)&(al<hi); print('  ',lo,hi,'occ',f(Q(v,oc)),'IR',f(Q(v,IR)),'table',f(Q(v)))
p=alb(IR); 
for lo,hi in ((0,.03),(.03,.035),(0,.035),(.035,.04),(.045,.07),(.07,.3)):
    v=belt&np.isfinite(oc)&(p>=lo)&(p<hi)&(abs(np.log(oc/IR))<.6); r=np.log(oc/IR)[v]; r2=np.log(L['FIT']/L['Usui+2011'])[belt&(p>=lo)&(p<hi)]; print('dark by IR median %.3f-%.3f: occ/IR %.3f+-%.3f med %.3f (%d) | q IR %s, q occ %s'%(lo,hi,np.exp(r.mean()),r.std()/len(r)**.5,np.exp(np.median(r)),len(r),f(Q(v,IR)),f(Q(v,oc))))
# Tweedie: how large a random size error gives the fall by selection alone?
x=np.log(al[belt&(al>0)]); 
from scipy.stats import gaussian_kde
kd=gaussian_kde(x,bw_method=.07/x.std()); F=lambda y:(np.log(kd(y+.03))-np.log(kd(y-.03)))/.06
for a_,b_ in (('Masiero+2011','Usui+2011'),('Masiero+2011','WISEfix'),('Masiero+2011','Tedesco+2002a'),('Usui+2011','Tedesco+2002a'),('Usui+2011','WISEfix')):
    s=belt&(al<.1); r=np.log(L[a_]/L[b_])[s]; r=r[np.isfinite(r)]; print('scatter ln D',a_,b_,'std(clipped) %.3f, robust %.3f (%d); per list %.3f'%(r[abs(r)<.6].std(),1.4826*np.median(abs(r-np.median(r))),len(r),r[abs(r)<.6].std()/2**.5))
for sD in (.06,.08,.10,.12):
    s=[]
    for lo,hi in ((0,.03),(.03,.035),(.035,.04),(.04,.045),(.045,.055)):
        y=x[(x>=np.log(max(lo,.01)))&(x<np.log(hi))]; s.append(np.exp(-2*sD**2*F(y)).mean())
    print('selection alone, size error %.2f: q/q0 in <3, 3-3.5, 3.5-4, 4-4.5, 4.5-5.5 %%:'%sD,np.round(s,3))
obsv=[Q(belt&(al>=lo)&(al<hi))[0]/.858 for lo,hi in ((0,.03),(.03,.035),(.035,.04),(.04,.045),(.045,.055))]; print('observed',np.round(obsv,3))
# explicit monte carlo : take a floor distribution? resample: true = deconvolved by assumption that listed M2011 scatter
