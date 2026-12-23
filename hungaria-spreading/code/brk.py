import io,contextlib,numpy as np,csv
with contextlib.redirect_stdout(io.StringIO()): from test import *
rng=np.random.default_rng(5); ok=(abs(x)<=1)&inb; v,s=T[:,12],T[:,13]; TT=np.load('combm.npy'); N_=np.load('normal.npy'); q_=dict(zip(N_[:,0],N_[:,4])); FM=set(np.load('members_first.npy')[:,0].astype(int))
AC={};C0={}
for f in big: k=(M[:,1]==f)&(abs(M[:,6])<=1); (AC[f],C0[f]),*_=np.linalg.lstsq(np.c_[np.ones(k.sum()),M[k,6]*10**(M[k,5]/5)],M[k,2],rcond=None)
def wm(v,s,w):
    w=w&np.isfinite(v)&(abs(v/s)<5); W=1/s[w]**2; m=(W*v[w]).sum()/W.sum(); return m*1e4,1e4/np.sqrt(W.sum()),w.sum()
print('(a) mean drift against distance, 1e-4 AU/Myr: all | members | in no family'); A_=TT[:,1]; mem=np.array([int(n) in FM for n in TT[:,0]])
for lo,hi in ((1.8,1.88),(1.88,1.92),(1.92,1.96),(1.96,2.05),(2.05,2.2),(2.2,2.3),(2.3,2.4),(2.4,2.5),(2.5,2.6),(2.6,2.7),(2.7,2.82),(2.82,3.0),(3.0,3.3)):
    w=(A_>=lo)&(A_<hi); print('   %.2f-%.2f '%(lo,hi),*['| %+6.2f +- %.2f (%d)'%wm(TT[:,12],TT[:,13],w&u) for u in (w,mem,~mem)],'| old %+6.2f +- %.2f'%wm(TT[:,8],TT[:,9],w)[:2],'new %+6.2f +- %.2f'%wm(TT[:,10],TT[:,11],w)[:2])
print('(c),(e)'); L=[]
for f in big:
    w=ok&(fam==f)
    if w.sum()>30: K,e,n,_=fit(v,s,shape,w); L.append((f,C0[f]*1e4,K*1e4,e*1e4,n,AC[f]))
L=np.array(L); 
def cm(w): W=1/L[w,3]**2; return '%+.2f +- %.2f'%((W*L[w,2]).sum()/W.sum(),W.sum()**-.5)
print('   all',cm(L[:,0]>0),'| without Hungaria',cm(L[:,0]!=3),'| narrow (C0 under 0.5)',cm(L[:,1]<.5),'| 0.5-1.5',cm((L[:,1]>=.5)&(L[:,1]<1.5)&(L[:,0]!=3)),'| wide over 1.5',cm((L[:,1]>=1.5)&(L[:,0]!=3)))
o=L[np.argsort(L[:,3])][:16]; [print('   family %3d centre %.3f C0 %.2f  K %+.2f +- %.2f  n %d'%(r[0],r[5],r[1],r[2],r[3],r[4])) for r in o]
