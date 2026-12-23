import io,contextlib,numpy as np
with contextlib.redirect_stdout(io.StringIO()): from test import *
TT=np.load('combm.npy'); A_=TT[:,1]; D_=TT[:,3]
def wm(v,s,w,cap=1e9):
    w=w&np.isfinite(v)&(abs(v/s)<5)&(s>0); 
    if w.sum()<5: return (np.nan,np.nan,0)
    W=1/s[w]**2; f=max(1,np.sqrt(np.mean(((v[w]-(W*v[w]).sum()/W.sum())/s[w])**2))); return (W*v[w]).sum()/W.sum()*1e4,f*1e4/np.sqrt(W.sum()),w.sum()
G=((1.8,1.92),(1.92,1.96),(1.96,2.1),(2.1,2.3),(2.3,2.5),(2.5,2.6),(2.6,2.7),(2.7,2.82),(2.82,3.0),(3.0,3.1),(3.1,3.3)); S=((0,1.5),(1.5,3),(3,6),(6,12),(12,1000))
print('mean drift (1e-4 AU/Myr) by distance and size D km, ground without Rubin'); print('             ',*['%-24s'%('%g-%g'%s) for s in S])
for lo,hi in G: print('%.2f-%.2f'%(lo,hi),*['| %+6.2f +- %.2f (%5d)'%wm(TT[:,12],TT[:,13],(A_>=lo)&(A_<hi)&(D_>=p)&(D_<q)) for p,q in S])
print('the same, D over 6: gaia alone | old | new | rubin+gaia | radial/100 | normal')
for lo,hi in G: w=(A_>=lo)&(A_<hi)&(D_>=6); print('%.2f-%.2f'%(lo,hi),*['| %+6.2f +- %.2f'%tuple(np.array(wm(TT[:,c],TT[:,c+1],w)[:2])*k) for c,k in ((6,1),(8,1),(10,1),(14,1),(18,.01),(20,1))])
print('K by size, family constant and size trend out'); ok=(abs(x)<=1)&inb; v,s=T[:,12],T[:,13]
for nm,w in (('Hungaria',ok&(fam==3)),('others',ok&(fam!=3))):
    for p,q in ((0,.8),(.8,1.1),(1.1,1.5),(1.5,2.2),(2.2,3.5),(3.5,6),(6,99)):
        u=w&(D>=p)&(D<q)
        if u.sum()>40: K,e,n,_=fit(v,s,shape,u); K1,e1,_,_=fit(v,s,x*np.sqrt(2.5/a),u); print('  %-9s D %.1f-%.1f n %5d  median D %.2f  K %+.2f +- %.2f | drift per unit x (no 1/D) %+.2f +- %.2f'%(nm,p,q,n,np.median(D[u]),K*1e4,e*1e4,K1*1e4,e1*1e4))
