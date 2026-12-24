"""any convex body: free non-negative area for 812 facet directions, free scale per month; convex problem, solved by nnls and checked by its duality gap"""
import sys; sys.path.insert(0,'F:/Lopside/referee2'); from fit import *; from scipy.optimize import nnls; import time
def sph(n): k=np.arange(n)+.5; z=1-2*k/n; f=np.pi*(1+5**.5)*k; r=np.sqrt(1-z*z); return np.stack([r*np.cos(f),r*np.sin(f),z],1)
N=sph(int(812))
def design(d,lam,bet,P,c):
    p=pole(lam,bet); phi=2*np.pi*(d.t-T0)*24/P; E=body(p,d.E,phi); S=body(p,d.S,phi); m=np.maximum(E@N.T,0); m0=np.maximum(S@N.T,0); return np.where((m>0)&(m0>0),m*m0/np.maximum(m+m0,1e-9)*(1-c)+c*m*m0,0)
def solve(d,lam,bet,P,c,it=4,x=None):
    A=design(d,lam,bet,P,c); L=10**(-.4*d.m); gs=np.unique(d.g); G=[(d.g==g) for g in gs]; u=np.array([(A[k].mean(1)).mean()/L[k].mean() for k in G])
    for _ in range(it):
        us=sum(k*v for k,v in zip(G,u)); w=1/(d.e*.921*L*us); M=np.column_stack([A]+[-L*k for k in G])*w[:,None]; B=300.; M=np.vstack([M,np.r_[np.ones(A.shape[1]),np.zeros(len(G))]*B]); b=np.r_[np.zeros(len(L)),B]; x,rn=nnls(M,b,maxiter=20000); u=x[-len(G):]
    g=x[:-len(G)]; f=A@g; us=sum(k*v for k,v in zip(G,u)); r=-2.5*np.log10(f/(L*us)); grad=M.T@(M@x-b); chi=((r/d.e)**2).sum()
    return chi,g,r,(grad.min(),(x*grad).max(),x.sum())
if __name__=='__main__':
    d=Data(1365,ztf=False); t=time.time()
    for l,b in ((325,58),(152,48)):
        for c in (0.,.1,.5):
            for P in (31.464,31.466,31.468): chi,g,r,kk=solve(d,l,b,P,c); print((l,b),c,P,'chi2 %.0f'%chi,'rms',{int(s):round(float(r[d.g==s].std()),4) for s in np.unique(d.g)},'facets',(g>0).sum(),'KKT min grad %.2g compl %.2g'%kk[:2],'%.0fs'%(time.time()-t),flush=True)
