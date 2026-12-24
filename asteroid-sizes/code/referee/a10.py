from com import *
rng=np.random.default_rng(5); alb=lambda d:1329**2/d**2*10**(-.4*H)
def og_(i):
    v=[(d,abs(e or 0)) for d,e,m,b,_ in K.get(i,[]) if d and m=='OCC']; v=[x for x in v if 0<x[1]<.12*x[0]]
    if not v: return np.nan
    w=np.array([1/((x[1]/x[0])**2+.04**2) for x in v]); return np.exp((w*np.log([x[0] for x in v])).sum()/w.sum())
og=np.array([og_(i) for i in n]); oc=np.array([np.median([d for d,e,m,b,_ in K.get(i,[]) if d and m=='OCC'] or [np.nan]) for i in n]); IR=np.array([np.median([d for d,e,m,b,_ in K.get(i,[]) if d and m in ('NEATM','STM','TPM')] or [np.nan]) for i in n]); p=alb(IR)
for nm,o in (('all OCC',oc),('good OCC',og)):
    for lo,hi in ((0,.035),(.035,.04),(.04,.045),(.045,.07)):
        v=belt&np.isfinite(o)&(p>=lo)&(p<hi)&(abs(np.log(o/IR))<.6); r=np.log(o/IR)[v]; print(nm,'picked by heat median',lo,hi,'n',v.sum(),'occ/IR %.3f+-%.3f'%(np.exp(r.mean()),r.std()/max(1,len(r))**.5),'q heat',f(Q(v,IR)),'q occ',f(Q(v,o)),'slow share %.2f lying>50 %.2f D med %.0f th %.0f'%(np.mean(per[v]>50),np.mean(obf[v]>50),np.median(D[v]),np.median(th[v])))
v=belt&(p<.035); print('heat-dark share with table size = heat dark; n',v.sum(),'in table <.035:',(al[v]<.035).sum())
# same 1-list numbers for page: 1/0.874 etc
print(1/.874,1/.874**3,1/.892,1/.892**3,1.11**3)
