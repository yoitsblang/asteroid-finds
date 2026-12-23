import spintest as SM; from spintest import *
S=np.load('shift.npy'); sd={int(r[0]):r[1:] for r in S}; R=np.array([sd.get(int(n),[np.nan]*2) for n in T[:,0]]); w0=ok&np.isfinite(R).all(1); rng=np.random.default_rng(4)
def des(cols,w):
    v=np.r_[T[w,8],T[w,10]]; s=np.r_[T[w,9],T[w,11]]; g=abs(v/s)<5; X=[np.r_[c1[w],c2[w]] for c1,c2 in cols]; z=np.r_[zone[w],zone[w]+3]; h=np.r_[H[w],H[w]]; W=1/s**2*g; return v,s,X,z,h,W,g
def run(cols,w,boot=200):
    v,s,X,z,h,W,g=des(cols,w); P=[SM.proj(x[g],W[g],z[g],h[g]) for x in X]; V=SM.proj(v[g],W[g],z[g],h[g]); W=W[g]; A=np.array([[(W*a*b).sum() for a in P] for b in P]); B=np.array([(W*a*V).sum() for a in P]); x=np.linalg.solve(A,B); c2=(W*(V-sum(k*p for k,p in zip(x,P)))**2).sum(); n=w.sum(); id_=np.r_[np.arange(n),np.arange(n)][g]; bs=[]
    for _ in range(boot): r=rng.poisson(1.,n)[id_]*W; A=np.array([[(r*a*b).sum() for a in P] for b in P]); bs.append(np.linalg.solve(A,np.array([(r*a*V).sum() for a in P])))
    return x,np.std(bs,0),c2
push=(G*co,G*co); shift=(co*R[:,0],co*R[:,1]); sg=np.sign(co)
x,e,c0=run([push],w0); print('push alone: K2 = %+.2f +- %.2f e-4, chi2 %.1f'%(x[0]*1e4,e[0]*1e4,c0)); y,f,c1=run([shift],w0); print('constant shift alone: %+.2f +- %.2f mas, chi2 %.1f (push fits better by %.1f)'%(y[0],f[0],c1,c1-c0)); z,g,c2=run([push,shift],w0); print('both together: K2 = %+.2f +- %.2f e-4, shift %+.2f +- %.2f mas'%(z[0]*1e4,g[0]*1e4,z[1],g[1]))
