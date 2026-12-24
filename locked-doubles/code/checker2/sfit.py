"""fit of ONE star-shaped body of any concavity (or two separate star-shaped bodies) to TESS + ZTF"""
import sys; sys.path.insert(0,'F:/Lopside/referee2'); from fit import *; from star import *; import time
def thin(d,seed=0):
    k=np.zeros(len(d.t),bool)
    for g in np.unique(d.g):
        i=np.where(d.g==g)[0]
        if g>=1000: k[i]=True
        elif g in(90,91): k[i[::2]]=True
        else:
            y=d.m[i]-np.median(d.m[i]); k[i[(y>.05)|(np.arange(len(i))%2==0)]]=True
    for a in('t','m','e','al','E','S','g','B','good'): setattr(d,a,getattr(d,a)[k])
    # weights: thinned bins carry the weight they stand for is NOT applied: errors stay per point
    return d
class SF:
    def __init__(s,d,L,K=1,n=3): s.d=d; s.st=Star(L,K,n); s.nc=s.st.nl-1; s.K=K; s.reg=np.maximum(s.st.deg[1:],1)/1.5
    def split(s,x):
        lam,bet,P,c=x[:4]; q=x[4:]
        if s.K==1: return lam,bet,P,c,np.r_[0.,q][None],np.zeros((1,3))
        co=np.zeros((2,s.nc+1)); co[0]=q[:s.nc+1]; co[1]=q[s.nc+1:2*s.nc+2]; return lam,bet,P,c,co,np.array([[-.5,0,0],[.5,0,0]])
    def mm(s,x):
        lam,bet,P,c,co,C=s.split(x); d=s.d; p=pole(lam,bet); phi=2*np.pi*(d.t-T0)*24/(31.466+P if P<5 else P); f=s.st(co,C,body(p,d.E,phi),body(p,d.S,phi),abs(c)); return -2.5*np.log10(np.maximum(f,1e-9))
    def res(s,x):
        r=s.d.lin(s.mm(x)); r=np.sign(r)*np.where(abs(r)<3,abs(r),np.sqrt(np.maximum(6*abs(r)-9,0))); q=x[4:]; g=q*s.reg if s.K==1 else np.r_[q[1:s.nc+1]*s.reg,q[s.nc+2:]*s.reg]; return np.r_[r,g]
    def run(s,x,it=25,tmax=600,verbose=1,h=None,lam=1e-2):
        """own Levenberg-Marquardt, forward differences"""
        x=np.array(x,float); st=np.r_[1.,1.,.0015,.05,np.full(len(x)-4,.025)] if h is None else h; t0=time.time(); r=s.res(x); c=r@r; hist=[c]
        for k in range(it):
            J=np.empty((len(r),len(x)))
            for i in range(len(x)): y=x.copy(); y[i]+=st[i]; J[:,i]=(s.res(y)-r)/st[i]
            H=J.T@J; g=J.T@r; D=np.diag(H)+1e-9; ok=False
            for _ in range(8):
                dx=-np.linalg.solve(H+np.diag(lam*D),g); dx=np.clip(dx,-np.r_[8,8,.01,.1,np.full(len(x)-4,.25)],np.r_[8,8,.01,.1,np.full(len(x)-4,.25)]); y=x+dx; y[3]=np.clip(y[3],0,1); r2=s.res(y)
                if r2@r2<c: ok=True; break
                lam*=5
            if not ok: break
            x=y; dc=c-r2@r2; r=r2; c=r@r; lam=max(lam/6,1e-6); hist.append(c)
            if verbose>1: print('    it',k,round(c),'%.0f s'%(time.time()-t0),flush=True)
            if dc<.0007*c or time.time()-t0>tmax: break
        return x,c,hist
    def rep(s,x):
        r,_=s.d.lin(s.mm(x),True); return f'chi2 {np.sum((r/s.d.e)**2):.0f} robust {np.sum(np.where(abs(r/s.d.e)<3,(r/s.d.e)**2,6*abs(r/s.d.e)-9)):.0f} n {len(r)} '+' '.join(f'{g}:{np.sqrt(np.mean(np.clip(r[s.d.g==g],-.4,.4)**2)):.4f}' for g in np.unique(s.d.g)),r
def shape_coef(st,C,A,R):
    """radius function of a union of ellipsoids seen from the origin (last exit)"""
    D=np.vstack([st.v,CD]); Y=np.vstack([st.Yv,st.Yc]); r=np.zeros(len(D))
    for c,a,z in zip(C,A,R):
        co,si=np.cos(z),np.sin(z); M=np.array([[co,si,0],[-si,co,0],[0,0,1]]); e=(D@M.T)/a; s_=(-c@M.T)/a; aa=(e**2).sum(1); b=e@s_; q=(s_**2).sum()-1; dd=b*b-aa*q; t=np.where(dd>0,(-b+np.sqrt(np.maximum(dd,0)))/aa,0); r=np.maximum(r,t)
    r=np.maximum(r,.02); return np.linalg.lstsq(np.vstack([Y,1e-3*np.eye(Y.shape[1])]),np.r_[np.log(r),np.zeros(Y.shape[1])],rcond=None)[0]
