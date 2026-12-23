import io,contextlib,numpy as np
with contextlib.redirect_stdout(io.StringIO()): from hun import *
inc=np.array([ME[k][4] if k in ME else np.nan for k in n3]); ecc=np.array([ME[k][3] if k in ME else np.nan for k in n3]); Hm=np.array([ME[k][5] if k in ME else np.nan for k in n3]); w=ins&(abs(T3[:,12]/T3[:,13])<5); rng=np.random.default_rng(3)
C=np.c_[da[w],ecc[w],inc[w],Hm[w],T3[w,2]]; print('correlation of a with e, sin i, H, G:',np.round(np.corrcoef(C.T)[0,1:],2)); v,s=T3[w,12],T3[w,13]
def mf(cols,r):
    A=np.c_[np.ones(len(v)),C[:,cols]-C[:,cols].mean(0)]; W=r/s**2; return np.linalg.solve(A.T@(W[:,None]*A),A.T@(W*v))[1:]*1e4
for nm,c in (('a',[0]),('sin i',[2]),('a, sin i',[0,2]),('a, e, sin i, H',[0,1,2,3])):
    b=mf(c,np.ones(len(v))); B=np.array([mf(c,rng.poisson(1.,len(v))) for _ in range(400)]).std(0); print('%-16s'%nm,' '.join('%+.1f +- %.1f (%.1f)'%(p,q,p/q) for p,q in zip(b,B)))
