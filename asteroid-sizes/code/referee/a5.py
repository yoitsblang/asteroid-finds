from com import *
L=dict(np.load('lists.npz')); rng=np.random.default_rng(5)
def occ(i):
    v=[(d,e) for d,e,m,b,_ in K.get(i,[]) if d and m=='OCC']; 
    return (float(np.median([x[0] for x in v])),len(v)) if v else (np.nan,0)
def occg(i):
    v=[(d,abs(e or 0)) for d,e,m,b,_ in K.get(i,[]) if d and m=='OCC']; v=[x for x in v if 0<x[1]<.12*x[0]]
    if not v: return np.nan
    w=np.array([1/((x[1]/x[0])**2+.04**2) for x in v]); return np.exp((w*np.log([x[0] for x in v])).sum()/w.sum())
oc=np.array([occ(i)[0] for i in n]); og=np.array([occg(i) for i in n]); alb=lambda d:1329**2/d**2*10**(-.4*H)
IR=np.array([np.median([d for d,e,m,b,_ in K.get(i,[]) if d and m in ('NEATM','STM','TPM')] or [np.nan]) for i in n])
ok=belt&(oc/D>.4)&(oc/D<2.5)
print('--- occultation subset: q with occ size, q with table size same ones, and size stats')
for nm,o in (('median of all OCC',oc),('OCC with err<12% weighted',og)):
    for lo,hi in ((0,.03),(.03,.035),(.035,.04),(0,.035),(0,.04),(.03,.04),(.04,.045),(.045,.055),(.055,.07),(.045,.1)):
        w=ok&np.isfinite(o)&(al>=lo)&(al<hi)
        if w.sum()<5: print(lo,hi,w.sum()); continue
        r=np.log(o[w]/D[w]); print('%s %.3f-%.3f occ %s table %s | occ/table mean %.3f+-%.3f med %.3f | D med %.0f G %.1f | albedo from occ <.035: %d, <.04: %d, <.045: %d'%(nm[:10],lo,hi,f(Q(w,o)),f(Q(w)),np.exp(r.mean()),r.std()/w.sum()**.5,np.exp(np.median(r)),np.median(D[w]),np.median(G[w]),(alb(o)[w]<.035).sum(),(alb(o)[w]<.04).sum(),(alb(o)[w]<.045).sum()))
print('dark without occ: ',f(Q(belt&(al>=.03)&(al<.035)&~np.isfinite(oc))),f(Q(belt&(al>=.035)&(al<.04)&~np.isfinite(oc))),'D med',np.median(D[belt&(al<.04)&~np.isfinite(oc)]))
print('dark, D matched >40 km table q:',f(Q(belt&(al>=.03)&(al<.04)&(D>40))),'control .045-.07 D>40',f(Q(belt&(al>=.045)&(al<.07)&(D>40))))
print('dark by OCC (occ albedo<.035) q with occ',f(Q(ok&(alb(og)<.035),og)),'with IR',f(Q(ok&(alb(og)<.035),IR)),' occ .035-.04',f(Q(ok&(alb(og)>.035)&(alb(og)<.04),og)),' occ .045-.07',f(Q(ok&(alb(og)>.045)&(alb(og)<.07),og)))
print('--- select with A, measure with B')
Ls={'M2011':L['Masiero+2011'],'AKARI':L['Usui+2011'],'WISEfix':L['WISEfix'],'IRAS':L['Tedesco+2002a'],'FIT':L['FIT']}
dset=set(np.load('../order.npy')[:944].tolist())
for A in Ls:
    for B in Ls:
        if A==B or (A,B) in (('M2011','FIT'),('FIT','M2011')): continue
        s=belt&np.isfinite(Ls[A])&np.isfinite(Ls[B]); pA=alb(Ls[A]); r=[]
        for lo,hi in ((0,.03),(.03,.035),(.035,.04),(.045,.07)):
            w=s&(pA>=lo)&(pA<hi); r.append('%.3f-%.3f own %.3f other %s'%(lo,hi,Q(w,Ls[A])[0],f(Q(w,Ls[B]))))
        print(A,'->',B,' | '.join(r))
