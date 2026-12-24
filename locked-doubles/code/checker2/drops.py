"""drop shapes: flux = smooth(4 harmonics) x [1 - D*trap(phase)], two drops, free centre, half width at top W, half width at bottom w0, depth"""
import sys; sys.path.insert(0,'F:/Lopside/referee2'); from fold import clean,W as WIN; import numpy as np; from scipy.optimize import least_squares,minimize_scalar
def trap(x,W,w): x=abs(x); return np.clip((W-x)/max(W-w,1e-4),0,1)
def wrap(x): return (x+.5)%1-.5
def model(q,p,nh):
    x1,W1,w1,D1,x2,W2,w2,D2=q[:8]; c=q[8:]; s=c[0]+sum(c[2*j-1]*np.cos(2*np.pi*j*p)+c[2*j]*np.sin(2*np.pi*j*p) for j in range(1,nh+1)); return s*(1-D1*trap(wrap(p-x1),W1,w1))*(1-D2*trap(wrap(p-x2),W2,w2))
def go(p,f,e,nh=4,x0=None,smooth=0):
    q0=np.r_[x0[0],.045,.004,.4,x0[1],.045,.004,.4,1,np.zeros(2*nh)]; lo=np.r_[x0[0]-.04,.01,0,0,x0[1]-.04,.01,0,0,.2,-np.ones(2*nh)]; hi=np.r_[x0[0]+.04,.2,.05,.95,x0[1]+.04,.2,.05,.95,3,np.ones(2*nh)]
    r=least_squares(lambda q:(model(q,p,nh)-f)/e,q0,bounds=(lo,hi),loss='soft_l1',x_scale=np.maximum(abs(q0),.02)); C=np.linalg.pinv(r.jac.T@r.jac); s=1.4826*np.median(abs((model(r.x,p,nh)-f)/e)); return r.x,np.sqrt(np.diag(C))*s,s
def nodrop(p,f,e,nh):
    A=np.column_stack([np.ones(len(p))]+[g(2*np.pi*j*p) for j in range(1,nh+1) for g in(np.cos,np.sin)])/e[:,None]; c=np.linalg.lstsq(A,f/e,rcond=None)[0]; r=A@c-f/e; return (np.minimum(abs(r),5)**2).sum()
if __name__=='__main__':
    n,s=int(sys.argv[1]),int(sys.argv[2]); P=float(sys.argv[3]); bh=float(sys.argv[4]) if len(sys.argv)>4 else 1/6; nh=4
    for ap,nm in ((2,'r=2'),(0,'r=1'),(4,'r=3')):
        R,y,e,r,_,fr,*_=clean(n,s,ap=ap,bin_h=bh,P=P,clip=4,nh=14); p=((R[:,0]-2460000)*24/P)%1; f=10**(-.4*y); ef=f*np.hypot(e,.01)*.92
        h=np.histogram(p,40,weights=f)[0]/np.maximum(np.histogram(p,40)[0],1); b=(np.arange(40)+.5)/40; i=np.argmin(h); x0=[b[i],(b[i]+.5)%1]; x0=sorted(x0); q,dq,sc=go(p,f,ef,nh,x0)
        print(f'{n} s{s} {nm}: drop1 centre {q[0]:.4f}+-{dq[0]:.4f} half-width top {q[1]:.4f}+-{dq[1]:.4f} bottom {q[2]:.4f}+-{dq[2]:.4f} depth {q[3]:.3f}+-{dq[3]:.3f} | drop2 {q[4]:.4f}+-{dq[4]:.4f} {q[5]:.4f}+-{dq[5]:.4f} {q[6]:.4f} {q[7]:.3f}+-{dq[7]:.3f} | scale {sc:.2f}')
        if ap!=2: continue
        rr=(model(q,p,nh)-f)/ef; c0=(np.minimum(abs(rr),5)**2).sum(); print('   chi2 with drops',round(c0),'n',len(p),' smooth fold, harmonics 4,8,12,16,20:',[round(nodrop(p,f,ef,k)) for k in(4,8,12,16,20)])
        T=R[:,0]; tm=np.median(T); cyc=np.floor((T-2460000)*24/P-q[0]+.25).astype(int)
        for lab,k in (('first half',T<tm),('second half',T>=tm),('even turns',cyc%2==0),('odd turns',cyc%2==1)):
            a,da,_=go(p[k],f[k],ef[k],nh,x0); print(f'   {lab:12s} c {a[0]:.4f} {a[4]:.4f}  W {a[1]:.4f} {a[5]:.4f} +-{da[1]:.4f}  D {a[3]:.3f} {a[7]:.3f} +-{da[3]:.3f}')
        # single events
        L=[]; num=np.round
        for j,(c_,W_) in enumerate(((q[0],q[1]),(q[4],q[5]))):
            u=(T-2460000)*24/P-c_; N=np.round(u); 
            for z in np.unique(N):
                k=(N==z)&(abs(u-z)<W_*1.3)
                if k.sum()<8: continue
                g=lambda d:(np.minimum(abs((model(q,(p[k]-d)%1,nh)-f[k])/ef[k]),5)**2).sum(); ds=np.linspace(-.03,.03,121); v=np.array([g(d) for d in ds]); i=v.argmin(); de=np.sqrt(1/max(1e-9,np.polyfit(ds[max(0,i-6):i+7],v[max(0,i-6):i+7],2)[0])) if 5<i<115 else np.nan; scl=(f[k]/model(q,(p[k]-ds[i])%1,nh)).min(); L.append((j,z,ds[i]*P*60,de*P*60*sc,k.sum(),(f[k].min())))
        L=np.array(L); print('   single drops: n',len(L),'O-C min: rms %.1f'%np.nanstd(L[:,2]),'typ err %.1f'%np.nanmedian(L[:,3]),'min flux range',L[:,5].min().round(2),L[:,5].max().round(2)); g=np.isfinite(L[:,3]); xx=(L[:,1]+.5*L[:,0]); c=np.polyfit(xx[g],L[g,2],1,w=1/np.maximum(L[g,3],3)); print('   trend min/turn %.2f -> synodic period in this month %.3f h'%(c[0],P+c[0]/60)); print('   ',' '.join(f'{int(a[1])}{"ab"[int(a[0])]}:{a[2]:+.0f}' for a in L))
