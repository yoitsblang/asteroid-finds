import sys; sys.path.insert(0,'F:/Lopside/referee2'); from ren import *; from scipy.optimize import least_squares; import pickle
class Data:
    def __init__(d,n,floor={70:.015,71:.012,90:.006,91:.006,68:.02,49:.02,45:.04},ztf=True,secs=None,zf=.02):
        T=np.load(f'F:/Lopside/referee2/d_{n}.npy'); 
        if secs: T=T[np.isin(T[:,10],secs)]
        fl=np.array([floor[int(s)] for s in T[:,10]]); z=np.load(f'F:/Lopside/referee2/z_{n}.npz'); k=(z['e']<.12)&(z['t']>0) if ztf else np.zeros(len(z['t']),bool)
        d.t=np.r_[T[:,0],z['t'][k]]; d.m=np.r_[T[:,1],z['m'][k]]; d.e=np.r_[np.hypot(T[:,2],fl),np.hypot(z['e'][k],zf)]; al=np.r_[T[:,3],z['al'][k]]; d.al=al; d.E=np.r_[T[:,4:7],z['E'][k]]; d.S=np.r_[T[:,7:10],z['S'][k]]; d.g=np.r_[T[:,10],1000+z['b'][k]].astype(int)
        B=[]
        for s in np.unique(d.g):
            q=(d.g==s)*1.; B.append(q); 
            if s<1000: 
                if np.ptp(al[d.g==s])>2: B.append(q*(al-al[d.g==s].mean()))
            else: B+= [q*al/20,q*np.exp(-al/3)]
        d.B=np.array(B).T; d.n0=n; d.good=np.ones(len(d.t),bool)
    def lin(d,mm,full=False):
        r=d.m-mm; w=1/d.e; A=d.B*w[:,None]; g=d.good; c=np.linalg.lstsq(A[g],(r*w)[g],rcond=None)[0]; return np.where(g,r*w-A@c,0.) if not full else (r-d.B@c,c)
T0=2460240.
def mags(d,C,A,R,lam,bet,P,phi0,c,Q,alb=None):
    p=pole(lam,bet); phi=np.radians(phi0)+2*np.pi*(d.t-T0)*24/P; E=body(p,d.E,phi); S=body(p,d.S,phi); f=flux(C,A,R,E,S,c,Q,np.ones(len(C)) if alb is None else alb); return -2.5*np.log10(np.maximum(f,1e-6))
Q0=disc(600)
def two(x):
    """x: lam bet P phi0 c a1 b1 c1 a2 b2 c2 psi1 psi2 ; separation 1; centre of the pair in the middle (irrelevant)"""
    a1,b1,c1,a2,b2,c2,p1,p2=x[5:13]; return np.array([[-.5,0,0],[.5,0,0]]),np.abs(np.array([[a1,b1,c1],[a2,b2,c2]])),np.radians([p1,p2])
def contact(x):
    """ellipsoids touch or overlap: f share of the long axis, o overlap >=0"""
    f,o,b1,c1,b2,c2,p1,p2=x[5:13]; o=abs(o); return np.array([[-.5,0,0],[.5,0,0]]),np.abs(np.array([[f*(1+o),b1,c1],[(1-f)*(1+o),b2,c2]])),np.radians([p1,p2])
def neck(x):
    C,A,R=two(x); bn,cn=np.abs(x[13:15]); return np.vstack([C,[[0,0,0]]]),np.vstack([A,[[.5,bn,cn]]]),np.r_[R,0.]
def resid(x,d,shape,Q=Q0): return d.lin(mags(d,*shape(x),*x[:4],x[4],Q))
SC=np.array([3,3,.002,3,.1]+[.03]*30)
def run(d,shape,x0,lo,hi,clip=True,nfev=60,verbose=0):
    x0=np.clip(np.array(x0,float),np.array(lo)+1e-6,np.array(hi)-1e-6); n=len(x0); sc=SC[:n].copy()
    if n>=13: sc[11:13]=3
    r=least_squares(resid,x0,args=(d,shape),bounds=(lo,hi),x_scale=sc,diff_step=None,loss='soft_l1',f_scale=3.,max_nfev=nfev,method='trf',jac=lambda x,d,sh:num(x,d,sh,sc,lo,hi)); return r
def num(x,d,shape,sc,lo,hi):
    f0=resid(x,d,shape); J=np.empty((len(f0),len(x)))
    for i in range(len(x)):
        h=sc[i]*.08; y=x.copy(); y2=x.copy(); y[i]=min(x[i]+h,hi[i]); y2[i]=max(x[i]-h,lo[i]); J[:,i]=(resid(y,d,shape)-resid(y2,d,shape))/(y[i]-y2[i])
    return J
def report(d,x,shape,lab=''):
    r,c=d.lin(mags(d,*shape(x),*x[:4],x[4],Q0),True); s=f'{lab} chi2 {np.sum((r/d.e)[d.good]**2):.0f} n {d.good.sum()} rms(mag): '+' '.join(f'{g}:{np.sqrt(np.mean(r[(d.g==g)&d.good]**2)):.4f}' for g in np.unique(d.g)); return s,r
