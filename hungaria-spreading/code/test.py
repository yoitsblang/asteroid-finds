"""test.py [open]: the one test of RULES.md. Without 'open': expected strength and the shuffled control only."""
import numpy as np,json,sys
T=np.load('combm.npy'); M=np.load('members.npy'); X={int(r[0]):r for r in M if r[1]>0}; T=T[[int(n) in X for n in T[:,0]]]; B=json.load(open('bft.json')); BD,Bc=B['d'],B['cols']
fam=np.array([X[int(n)][1] for n in T[:,0]]).astype(int); H=np.array([X[int(n)][5] for n in T[:,0]]); x=np.array([X[int(n)][6] for n in T[:,0]]); a=T[:,1]
al={}; 
for r in M:
    q=BD.get(str(int(r[0])))
    if q and q[0] and r[7]>=0 and abs(r[6])<=1: al.setdefault(int(r[1]),[]).append(q[0])
pv={f:np.median(v) if len(v)>=5 else np.nan for f,v in al.items()}; p=np.array([pv.get(f,np.nan) for f in fam]); p=np.where(np.isfinite(p),p,np.where(a<2.5,.2,np.where(a<2.82,.14,.09))); D=1329/np.sqrt(p)*10**(-H/5)
SRC=dict(gaia=6,old=8,new=10,ground=12,rubin=14,all=16,radial=18,normal=20); shape=x/D*np.sqrt(2.5/a); u,c=np.unique(M[abs(M[:,6])<=1,1].astype(int),return_counts=True); big=set(u[c>=100].tolist()); inb=np.array([f in big for f in fam])
def proj(m,W,f,h):
    """takes a free constant and a free size trend per family out of m (weights W)"""
    u,i=np.unique(f,return_inverse=True); n=len(u); B=lambda q:np.bincount(i,q,n); S=B(W); hh=h-(B(W*h)/S)[i]; Sh=np.maximum(B(W*hh*hh),1e-300); q=m-(B(W*m)/S)[i]; return q-(B(W*hh*q)/Sh)[i]*hh
def fit(v,s,m,w,boot=0,rng=None,off=True,fa=None):
    fa=fam if fa is None else fa; w=w&np.isfinite(v)&(s>0); z=v/np.where(s>0,s,1); w=w&(abs(z)<5); f=max(1.,np.sqrt(np.mean(z[w]**2))); W=1/(s[w]*f)**2; V=v[w]; Q=m[w]
    if off: Q=proj(Q,W,fa[w],H[w]); V=proj(V,W,fa[w],H[w])
    A=W*V*Q; B=W*Q*Q; K=A.sum()/B.sum(); e=1/np.sqrt(B.sum())
    if boot:
        k=[]; 
        for _ in range(boot): r=rng.poisson(1.,len(A)); k.append((r*A).sum()/(r*B).sum())
        e=np.std(k)
    return K,e,w.sum(),f
if __name__=='__main__':
    rng=np.random.default_rng(1); ok=(abs(x)<=1)&inb; print(len(T),'asteroids,',ok.sum(),'in the test, families',len(big))
    for k in ('gaia','old','new','ground','rubin','all'):
        v,s=T[:,SRC[k]],T[:,SRC[k]+1]; K,e,n,f=fit(v,s,shape,ok); e0=fit(v,s,shape,ok,off=False)[1]; sh=[]
        for _ in range(100):
            m=shape.copy(); q=np.lexsort((H+rng.normal(0,.3,len(H)),fam)); j=np.nonzero(ok[q])[0]; I=q[j]; y=x[I].copy(); g=np.arange(len(I))+rng.integers(1,12,len(I)); g=np.clip(g,0,len(I)-1); same=fam[I[g]]==fam[I]; y=np.where(same,x[I[g]],-x[I]*rng.choice([-1,1],len(I))); m[I]=y/D[I]*np.sqrt(2.5/a[I]); sh.append(fit(v,s,m,ok)[0])
        print('%-7s %6d used, errors widened x%.2f, error of K %.2fe-4, expected K 2.5e-4 = %.1f errors (without offsets %.1f) | shuffled: mean %+.2f scatter %.2f errors'%(k,n,f,e*1e4,2.5e-4/e,2.5e-4/e0,np.mean(sh)/e,np.std(sh)/e)+('' if 'open' not in sys.argv else '  || K = %+.2f +- %.2f e-4'%tuple(1e4*z for z in fit(v,s,shape,ok,400,rng)[:2])))
