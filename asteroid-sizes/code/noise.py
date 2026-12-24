"""noise model from the scatter alone (restricted likelihood; the orbit, S and S90 are free in every asteroid, S itself is never printed): variance = a^2 random + b^2 systematic + (c D)^2 shape + d^2 constant"""
import numpy as np,json,glob,sys
from scipy.optimize import minimize
S0={int(k):v for k,v in json.load(open('sizes.json'))['d'].items()}; D0=lambda n:S0[n][1] if S0[n][1] else 1329/np.sqrt(.12)*10**(-S0[n][0]/5)
def load():
    R=np.concatenate([np.load(f) for f in sorted(glob.glob('rows/*.npy'))]); n=R[:,0].astype(int); o=np.argsort(n,kind='stable'); R,n=R[o],n[o]; u,s=np.unique(n,return_index=True); return {int(k):R[i:j] for k,i,j in zip(u,s,np.r_[s[1:],len(R)])}
def var(r,p,D): return p[0]**2*r[:,2]+p[1]**2*r[:,3]+(p[2]*D*r[:,4])**2+p[3]**2
def reml(p,Q,grad=None):
    t=0.
    for n,(r,A,D) in Q.items():
        v=var(r,p,D); w=1/np.sqrt(v); M=A*w[:,None]; y=r[:,7]*w; q,R=np.linalg.qr(M); e=y-q@(q.T@y); t+=np.log(v).sum()+2*np.log(abs(np.diag(R))).sum()+np.minimum(e**2,16).sum()
    return t
if __name__=='__main__':
    X=load(); rng=np.random.default_rng(1); print(len(X),'asteroids'); 
    for lo,hi in ((12,1200),(12,20),(20,30),(30,60),(60,1200)):
        K=[n for n in X if lo<=D0(n)<hi and X[n][:,16].sum()>=20]; 
        if len(K)<60: continue
        K=rng.choice(K,min(len(K),500),replace=False); Q={}
        for n in K: r=X[n]; r=r[r[:,16]>0]; A=r[:,8:16].copy(); A/=np.sqrt((A**2).sum(0)); Q[n]=(r,A,D0(n))
        q=minimize(reml,[1.,.6,.015,.1],args=(Q,),method='Nelder-Mead',options=dict(maxfev=160,xatol=1e-3,fatol=1.)); print('D %4d-%4d km (%d): random x%.2f, systematic x%.2f, shape %.2f%% of D, constant %.3f mas | median error of a passage %.3f mas'%(lo,hi,len(K),*abs(q.x[:2]),abs(q.x[2])*100,abs(q.x[3]),np.median([np.sqrt(np.median(var(r,q.x,D))) for r,A,D in Q.values()])),flush=True)
