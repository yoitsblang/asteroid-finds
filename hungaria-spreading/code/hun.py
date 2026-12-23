import io,contextlib,numpy as np
with contextlib.redirect_stdout(io.StringIO()): from test import *
TT=np.load('combm.npy'); FM=np.load('members_first.npy'); ME={int(r[0]):r for r in M if r[1]==3}; mem1=set(FM[:,0].astype(int))
A=np.load('members.npy'); print('member columns',A.shape,'first list',FM.shape)
def line(xx,v,s,w,boot=500,rng=np.random.default_rng(4)):
    w=w&np.isfinite(v)&(s>0)&(abs(v/s)<5); X_,V,S=xx[w],v[w],s[w]
    def f(r): W=r/S**2; sw=W.sum(); m=(W*X_).sum()/sw; b=(W*(X_-m)*V).sum()/(W*(X_-m)**2).sum(); return b,(W*V).sum()/sw-b*m
    b0=f(np.ones(len(V))); B=np.array([f(rng.poisson(1.,len(V))) for _ in range(boot)]); return b0[0],B[:,0].std(),b0[1],B[:,1].std(),len(V)
n_=TT[:,0].astype(int); sel=(TT[:,1]<2.06)&(TT[:,1]>1.8); T3=TT[sel]; n3=n_[sel]; ap=np.array([ME[k][2] if k in ME else np.nan for k in n3]); xh=np.array([ME[k][6] if k in ME else np.nan for k in n3]); ac=1.944
isin=np.isfinite(xh); print('region',len(T3),'members',isin.sum(),'inside V',(abs(xh)<=1).sum(),'outside',(abs(xh)>1).sum(),'not member',(~isin).sum(),'of these in another first list',sum(int(k) in mem1 for k in n3[~isin]))
da=np.where(isin,ap,T3[:,1])-ac; g=lambda r:'slope %+6.1f +- %4.1f (%.1f) e-4 per AU per Myr, at centre %+.2f +- %.2f, n %d'%(r[0]*1e4,r[1]*1e4,r[0]/r[1],r[2]*1e4,r[3]*1e4,r[4])
for nm,w in (('inside V',isin&(abs(xh)<=1)),('outside V (|x|>1)',isin&(abs(xh)>1)),('  |x| 1 to 1.5',isin&(abs(xh)>1)&(abs(xh)<1.5)),('  |x| over 1.5',isin&(abs(xh)>1.5)),('not member',~isin),('|x|>1.5 and not member',(~isin)|(abs(xh)>1.5))):
    w=w&(abs(da)<.09); r=line(da,T3[:,12],T3[:,13],w); print('%-24s'%nm,g(r),'| median D %.1f'%np.median(T3[w,3]),'sd of a %.3f'%da[w].std())
ins=isin&(abs(xh)<=1); print('inside V by data:')
for nm,c in (('gaia alone',6),('old',8),('new',10),('ground',12),('radial',18),('normal',20)): r=line(da,T3[:,c],T3[:,c+1],ins); print('  %-11s'%nm,g(r))
r=line(da,T3[:,12],T3[:,13],ins); print('age = 1/slope = %.0f +- %.0f million years'%(1/r[0],r[1]/r[0]**2))
np.savez('hun.npz',n=n3,da=da,x=xh,T=T3)
