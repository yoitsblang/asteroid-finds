"""spintest.py [open]: Test B of RULES.md. Without 'open': expected strength and shuffled control only."""
import numpy as np,sys,glob,pickle,os; from test import proj
T=np.load('combm.npy'); _,i=np.unique(T[:,0],return_index=True); T=T[i]; S={int(r[0]):r for r in np.load('spin.npy')}; T=T[[int(n) in S for n in T[:,0]]]; P=np.array([S[int(n)] for n in T[:,0]]); a=T[:,1]
O=np.load('normal.npy'); on=dict(zip(O[:,0].astype(int),O[:,1:])); N=np.array([on[int(n)] for n in T[:,0]]); e=np.radians(23.4392911); Ax=np.c_[P[:,2],P[:,3]*np.cos(e)-P[:,4]*np.sin(e),P[:,3]*np.sin(e)+P[:,4]*np.cos(e)]   # ecliptic -> equatorial, like the orbit normals
qp=N[:,3]; N=N[:,:3]; co=(Ax*N).sum(1); H=T[:,2]; zone=np.digitize(a,[2.5,2.82]); al=np.where(np.isfinite(P[:,6]),P[:,6],np.array([.2,.14,.09])[zone]); Hm=np.load('Hmag.npy'); hd=dict(zip(Hm[:,0].astype(int),Hm[:,1])); Hq=np.array([hd.get(int(n),np.nan) for n in T[:,0]]); Hq=np.where(np.isfinite(Hq),Hq,H-3.3); D=np.where(np.isfinite(P[:,5]),P[:,5],1329/np.sqrt(al)*10**(-Hq/5)); G=1/D*np.sqrt(2.5/a)
SRC=dict(gaia=6,old=8,new=10,ground=12,rubin=14,all=16,radial=18,normal=20)
def fit(v,s,m,w,boot=0,rng=None):
    w=w&np.isfinite(v)&(s>0); z=v/np.where(s>0,s,1); w=w&(abs(z)<5); f=max(1.,np.sqrt(np.mean(z[w]**2))); W=1/(s[w]*f)**2; Q=proj(m[w],W,zone[w],H[w]); V=proj(v[w],W,zone[w],H[w]); A=W*V*Q; B=W*Q*Q; K=A.sum()/B.sum(); e=1/np.sqrt(B.sum())
    if boot: k=[]; [k.append((r*A).sum()/(r*B).sum()) for r in (rng.poisson(1.,len(A)) for _ in range(boot))]; e=np.std(k)
    return K,e,int(w.sum()),f
ok=(D<30)&(D>.3)&(a>2.0)&(a<3.5)&(qp>1.67)
def shuffle(rng):
    g=np.lexsort((H+rng.normal(0,.05,len(H)),zone)); sh=np.clip(np.arange(len(g))+rng.integers(1,30,len(g))*rng.choice([-1,1],len(g)),0,len(g)-1); c=np.empty(len(g)); c[g]=co[g[sh]]; return c
if __name__=='__main__':
    rng=np.random.default_rng(2); print(len(T),'asteroids with drift and spin;',(co[ok]>0).sum(),'forward',(co[ok]<0).sum(),'backward; median size %.1f km'%np.median(D[ok]))
    for k in SRC:
        v,s=T[:,SRC[k]],T[:,SRC[k]+1]; K,e_,n,f=fit(v,s,G*co,ok); sh=np.array([fit(v,s,G*shuffle(rng),ok)[0] for _ in range(100)])
        print('%-7s %6d used, errors widened x%.2f, error of K2 %.2fe-4, expected 2.5e-4 = %.1f errors | shuffled: mean %+.2f scatter %.2f errors'%(k,n,f,e_*1e4,2.5e-4/e_,sh.mean()/e_,sh.std()/e_)+('' if 'open' not in sys.argv else '  || K2 = %+.2f +- %.2f e-4'%tuple(1e4*z for z in fit(v,s,G*co,ok,400,rng)[:2])))
