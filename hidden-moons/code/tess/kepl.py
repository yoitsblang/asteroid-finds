"""Kepler orbit of the light centre from Gaia alone, with a chain (emcee-like stretch moves), and the times of the conjunctions it predicts"""
from geo import *
@nb.njit(cache=True)
def kepE(M,e):
    E=M+e*np.sin(M)
    for _ in range(30): E=E-(E-e*np.sin(E)-M)/(1-e*np.cos(E))
    return E
def model(o,p):
    """p: df (1e-4/d), pole lon, pole sin lat, e cos M0, e sin M0 (M0 = mean anomaly at tm)"""
    e=np.hypot(p[3],p[4]); M0=np.arctan2(p[4],p[3])
    if e>.8 or abs(p[2])>=1: return None
    f=o['f']+p[0]*1e-4; cb=np.sqrt(1-p[2]**2); n=np.array([cb*np.cos(p[1]),cb*np.sin(p[1]),p[2]]); h=np.array([0,0,1.]) if abs(o['pole'][2])<.9 else np.array([1.,0,0]); a=np.cross(h,n); a/=np.linalg.norm(a); b=np.cross(n,a); E=kepE((M0+2*np.pi*f*o['t'])%(2*np.pi),e); X=np.cos(E)-e; Y=np.sqrt(1-e*e)*np.sin(E); Q,y,V,s=o['base']; C=np.c_[V@a*X+V@b*Y,V@b*X-V@a*Y]; C=C-Q@(Q.T@C); return C,f,n,a,b,e,M0
def lnp(o,p,full=False):
    m=model(o,p)
    if m is None: return -np.inf
    C=m[0]; y=o['base'][1]; G=C.T@C; g=C.T@y; z=np.linalg.solve(G,g); c=(y**2).sum()-g@z
    if full: return c,z,m,G
    return -.5*c/o['sc']-np.log(max(np.hypot(p[3],p[4]),1e-3))*1.   # flat in e, not in area
def chain(o,nw=40,ns=1500,seed=1):
    rng=np.random.default_rng(seed); T=np.ptp(o['t']); p0=np.array([0,np.arctan2(o['pole'][1],o['pole'][0]),o['pole'][2],.05,.05]); best=None
    from scipy.optimize import minimize
    for a in np.arange(0,2*np.pi,np.pi/4):
        for e in (.1,.35):
            q=p0.copy(); q[3:]=e*np.cos(a),e*np.sin(a); r=minimize(lambda p:(lambda m:1e9 if m is None else lnp(o,p,True)[0])(model(o,p)),q,method='Nelder-Mead',options=dict(maxiter=900,xatol=1e-4,fatol=1e-3))
            if best is None or r.fun<best.fun: best=r
    W=best.x+rng.normal(size=(nw,5))*[.05/T*1e4,.05,.03,.03,.03]; L=np.array([lnp(o,w) for w in W]); bad=~np.isfinite(L); W[bad]=best.x; L[bad]=lnp(o,best.x); out=[]
    for i in range(ns):
        for h in (0,1):
            I=np.arange(h,nw,2); J=np.arange(1-h,nw,2)
            for k in I:
                z=(1+rng.random())**2/2; j=J[rng.integers(len(J))]; q=W[j]+z*(W[k]-W[j]); l=lnp(o,q)
                if np.log(rng.random())<4*np.log(z)+l-L[k]: W[k],L[k]=q,l
        if i>ns//3 and i%5==0: out.append(W.copy())
    return best,np.concatenate(out)
def times(o,p,S,E,rng=None):
    """conjunction times: list of (kind, side, times, latitude)"""
    c,z,m,G=lnp(o,p,True); C,f,n,a,b,e,M0=m
    if rng is not None: z=z+np.linalg.cholesky(np.linalg.inv(G)*o['sc'])@rng.normal(size=2)
    T=S[:,0]; lt=np.linalg.norm(E[:,1:],axis=1)/CL/86400; Ti=np.arange(T[0],T[-1],.02); l2=np.interp(Ti,T,lt); EE=kepE((M0+2*np.pi*f*(Ti-l2-o['tm']))%(2*np.pi),e); X=np.cos(EE)-e; Y=np.sqrt(1-e*e)*np.sin(EE); lonm=np.unwrap(np.arctan2(z[0]*Y+z[1]*X,z[0]*X-z[1]*Y)); r=1-e*np.cos(EE); out=[]
    for nm,Wv in (('shadow',-S[:,1:]),('sight',-E[:,1:])):
        U=Wv/np.linalg.norm(Wv,axis=1)[:,None]; lat=np.degrees(np.arcsin(U@n)); lon=np.interp(Ti,T,np.unwrap(np.arctan2(U@b,U@a)))
        for side,add in (('front',0),('behind',np.pi)):
            ph=lonm-lon-add; ks=np.arange(np.ceil(ph.min()/2/np.pi),np.floor(ph.max()/2/np.pi)+1); tt=np.interp(2*np.pi*ks,ph,Ti); out+=[(nm,side,q,np.interp(q,T,lat),np.interp(q,Ti,r)) for q in tt]
    return out,e
if __name__=='__main__':
    n,j0,j1=int(sys.argv[1]),float(sys.argv[2]),float(sys.argv[3]); o=orbit(n); Q,y,V,s=o['base']; b0,_,_,_=0,0,0,0; o['sc']=1.; c0=lnp(o,np.array([0,np.arctan2(o['pole'][1],o['pole'][0]),o['pole'][2],1e-6,0]),True)[0]; best,W=chain(o,ns=int(sys.argv[4]) if len(sys.argv)>4 else 1200); print(n,'passages',len(y),'chi2 circle %.1f, Kepler %.1f, e=%.3f'%(c0,best.fun,np.hypot(*best.x[3:])),'chain',len(W)); ec=np.hypot(W[:,3],W[:,4]); print('e: 16/50/84 %% %.3f %.3f %.3f  P %.5f+-%.5f'%(*np.percentile(ec,[16,50,84]),np.median(1/(o['f']+W[:,0]*1e-4)),np.std(1/(o['f']+W[:,0]*1e-4))))
    S=vec(n,'500@10',j0,j1); E=vec(n,'500@-95',j0,j1); rng=np.random.default_rng(3); R=[times(o,p,S,E,rng)[0] for p in W[rng.integers(len(W),size=300)]]; B,_=times(o,best.x,S,E)
    for nm in ('sight','shadow'):
        for side in ('front','behind'):
            for x in [x for x in B if x[0]==nm and x[1]==side]:
                q=[min((abs(z[2]-x[2]),z[2],z[3]) for z in r if z[0]==nm and z[1]==side) for r in R if any(z[0]==nm and z[1]==side for z in r)]; tt=np.array([z[1] for z in q]); la=np.array([z[2] for z in q]); print('  %-7s %-7s best %.2f  median %.2f (%.2f to %.2f) latitude %.1f+-%.1f distance %.2f'%(nm,side,x[2]-2459000,np.median(tt)-2459000,*(np.percentile(tt,[16,84])-2459000),np.median(la),la.std(),x[4]))
