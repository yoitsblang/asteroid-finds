"""gap between the two dips of each drop. Flux = smooth (nh harmonics) x poly - loss; dips = trapezoids with common half width per kind; synodic period free. compare: one flat-bottomed dip per drop, smooth folds"""
import sys; sys.path.insert(0,'F:/Lopside/referee3'); from g3 import *
T0=0.
wr=lambda x:(x+.5)%1-.5
tr=lambda x,W,w:np.clip((W-abs(x))/np.maximum(W-w,1e-4),0,1)
def dips(q,T,two):
    c1,c2,dP,g1,g2,Wa,Wb,wa,wb,Da1,Db1,Da2,Db2=q; p=T*24/(P0+dP*.1)-0.; t0=T0*24/(P0+dP*.1)-T0*24/P0; p=p-t0; L=np.zeros(len(T))
    if two:
        for c,g,Da,Db in ((c1,g1,Da1,Db1),(c2,g2,Da2,Db2)): x=wr(p-c); L+=Da*tr(x+g/2,Wa,wa)+Db*tr(x-g/2,Wb,wb)
    else:
        for c,D,W,w in ((c1,Da1,Wa,wa),(c2,Da2,Wb,wb)): L+=D*tr(wr(p-c),W,w)
    return L,p
def fit(D,two,nh,q0,free,deg=2,full=False,mult=True,nstart=1):
    T,f,e,g=D.T; free=np.array(free); C,_=lin(D,P0,1,deg)
    def res(z,ret=False):
        q=q0.copy(); q[free]=z; L,p=dips(q,T,two); H=np.column_stack([C]+[fn(2*np.pi*j*p) for j in range(1,nh+1) for fn in(np.cos,np.sin)]); M=H*(1-L)[:,None] if mult else H; y=f if mult else f+L; w=1/e; 
        c=np.linalg.lstsq(M*w[:,None],y*w,rcond=None)[0]; r=(M@c-y)*w; k=abs(r)<4; c=np.linalg.lstsq(M[k]*w[k,None],y[k]*w[k],rcond=None)[0]; r=(M@c-y)*w
        return (r,c,H,L,p) if ret else np.clip(r,-5,5)
    lo=np.array([q0[0]-.05,q0[1]-.05,-3,0,0,.008,.008,0,0,-.2,-.2,-.2,-.2]); hi=np.array([q0[0]+.05,q0[1]+.05,3,.12,.12,.12,.12,.06,.06,.9,.9,.9,.9]); sc=np.array([.01,.01,.3,.01,.01,.01,.01,.01,.01,.1,.1,.1,.1])
    best=None; rng=np.random.default_rng(0)
    for i in range(nstart):
        z0=q0[free]+(rng.normal(size=free.sum())*sc[free]*.7 if i else 0); r=least_squares(res,np.clip(z0,lo[free]+1e-6,hi[free]-1e-6),bounds=(lo[free],hi[free]),x_scale=sc[free],diff_step=1e-3)
        if best is None or r.cost<best.cost: best=r
    r=best; J=r.jac; q=q0.copy(); q[free]=r.x; dq=np.zeros(13); dq[free]=np.sqrt(np.diag(np.linalg.pinv(J.T@J))); return 2*r.cost,q,dq,res
if __name__=='__main__':
    which=sys.argv[1]
    if which=='46':
        for ap in (2,0,4):
            D0=raw(('46_2','46_3'),ap); f,k,s=clean(D0); D0=D0[k]; T0=np.median(D0[:,0]); D0[:,2]*=s;
            globals()['T0']=T0
            q0=np.array([.255,.755,0,.055,.055,.035,.035,.004,.004,.3,.3,.3,.3]); F2=[1]*13; one=q0.copy(); one[[5,6]]=.06; one[[7,8]]=.03; F1=[1,1,1,0,0,1,1,1,1,1,0,1,0]
            if ap==2:
                for nh in (3,4,5,6):
                    a=fit(D0,True,nh,q0,np.array(F2,bool),nstart=3); b=fit(D0,False,nh,one,np.array(F1,bool),nstart=3); print('nh',nh,'two dips chi2 %.0f'%a[0],'| one flat-bottomed dip %.0f'%b[0],'n',len(D0),'| gaps deg',(a[1][3:5]*360).round(2),'+-',(a[2][3:5]*360).round(2),'P %.3f+-%.3f'%(P0+a[1][2]*.1,a[2][2]*.1),flush=True)
                for nh in (6,8,10,12,14,16):
                    T=D0[:,0]; P=P0+a[1][2]*.1; C,H=lin(D0,P,nh,2); A=np.hstack([C,H]); w=1/D0[:,2]; c=np.linalg.lstsq(A*w[:,None],D0[:,1]*w,rcond=None)[0]; r=(A@c-D0[:,1])*w; kk=abs(r)<4; c=np.linalg.lstsq((A*w[:,None])[kk],(D0[:,1]*w)[kk],rcond=None)[0]; r=(A@c-D0[:,1])*w; print('   smooth fold harmonics',nh,'chi2 %.0f'%(np.clip(r,-5,5)**2).sum())
            x=fit(D0,True,4,q0,np.array(F2,bool),nstart=2); print('aperture',{0:1,2:2,4:3}[ap],'gaps',(x[1][3:5]*360).round(2),'+-',(x[2][3:5]*360).round(2),'half widths a,b',x[1][5:7].round(4),'+-',x[2][5:7].round(4),'depths',x[1][9:].round(3),'+-',x[2][9:].round(3),'centres',x[1][:2].round(4),'P %.3f'%(P0+x[1][2]*.1),flush=True)
            if ap==2: np.save('F:/Lopside/referee3/g4q.npy',x[1])
