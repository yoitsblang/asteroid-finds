"""circular orbit of the light centre: 4 free numbers (radius, phase, pole) + period; also the greatest radius that a moon can give for the size and period"""
from search import *
def poles(m=400):
    i=np.arange(m)+.5; z=1-2*i/m; p=np.pi*(1+5**.5)*i; r=np.sqrt(1-z*z); n=np.c_[r*np.cos(p),r*np.sin(p),z]; h=np.where(abs(n[:,2:])<.9,np.array([[0,0,1.]]),np.array([[1.,0,0]])); e1=np.cross(h,n); e1/=np.linalg.norm(e1,axis=1)[:,None]; return n,e1,np.cross(n,e1)
PN,E1,E2=poles()
@nb.njit(cache=True,fastmath=True)
def cscan(t,Q,y,V,F,E1,E2):
    """for each frequency: best fall of chi2 with a circle, its pole, and with a free ellipse left out"""
    n=len(t); q=Q.shape[1]; nf=len(F); o=np.zeros(nf); bp=np.zeros(nf,np.int64); C=np.zeros((n,6)); G=np.zeros((6,6)); g=np.zeros(6); H=np.zeros((q,6)); m=len(E1); W=np.zeros((q,q)); u=np.zeros(6); v=np.zeros(6)
    for k in range(nf):
        w=2*np.pi*F[k]
        for i in range(n):
            c=np.cos(w*t[i]); s=np.sin(w*t[i])
            for a in range(3): C[i,a]=V[i,a]*c; C[i,a+3]=V[i,a]*s
        for a in range(6):
            x=0.
            for i in range(n): x+=C[i,a]*y[i]
            g[a]=x
            for j in range(q):
                x=0.
                for i in range(n): x+=Q[i,j]*C[i,a]
                H[j,a]=x
        for a in range(6):
            for b in range(a+1):
                x=0.
                for i in range(n): x+=C[i,a]*C[i,b]
                for j in range(q): x-=H[j,a]*H[j,b]
                G[a,b]=x; G[b,a]=x
        best=0.; jb=0
        for p in range(m):
            for a in range(3): u[a]=E1[p,a]; u[a+3]=E2[p,a]; v[a]=E2[p,a]; v[a+3]=-E1[p,a]
            a11=0.;a12=0.;a22=0.;b1=0.;b2=0.
            for a in range(6):
                b1+=u[a]*g[a]; b2+=v[a]*g[a]; x=0.; z=0.
                for b in range(6): x+=G[a,b]*u[b]; z+=G[a,b]*v[b]
                a11+=u[a]*x; a12+=v[a]*x; a22+=v[a]*z
            d=a11*a22-a12*a12
            if d>1e-6*a11*a22:
                f=(a22*b1*b1-2*a12*b1*b2+a11*b2*b2)/d
                if f>best: best=f; jb=p
        o[k]=best; bp[k]=jb
    return o,bp
from scipy.optimize import minimize
def cfit(t,Q,y,V,f,n0):
    """refine frequency and pole; returns drop, f, pole, radius (km), error"""
    def cols(p):
        n=np.array([np.cos(p[2])*np.cos(p[1]),np.cos(p[2])*np.sin(p[1]),np.sin(p[2])]); h=np.array([0,0,1.]) if abs(n[2])<.9 else np.array([1.,0,0]); a=np.cross(h,n); a/=np.linalg.norm(a); b=np.cross(n,a); w=2*np.pi*(f+p[0]*1e-4); c,s=np.cos(w*t),np.sin(w*t); X=np.c_[V@a*c+V@b*s,V@b*c-V@a*s]; return X-Q@(Q.T@X),n
    def cost(p): X,_=cols(p); x=np.linalg.lstsq(X,y,rcond=None)[0]; return ((y-X@x)**2).sum()
    p0=[0,np.arctan2(n0[1],n0[0]),np.arcsin(n0[2])]; T=np.ptp(t); r=minimize(cost,p0,method='Nelder-Mead',options=dict(initial_simplex=np.array(p0)+np.array([[0,0,0],[.15/T*1e4,0,0],[0,.12,0],[0,0,.12]]),xatol=1e-4,fatol=1e-3,maxiter=400)); X,n=cols(r.x); x,_,_,_=np.linalg.lstsq(X,y,rcond=None); C=np.linalg.inv(X.T@X); R=np.hypot(*x); return (y**2).sum()-r.fun,f+r.x[0]*1e-4,n,R,np.sqrt(x@C@x)/R,y-X@x
def greatest(D,P,rho=2.):
    """greatest light-centre radius (km) of a moon of any size at period P days: 0.0898 of the distance, D the size of an equal ball for the pair"""
    M=rho*1e12*np.pi/6*D**3; a=(6.674e-11*M*(P*86400)**2/39.478)**(1/3)/1e3; return .0898*a
def table(r,D,pmin=.5,pmax=400.,over=3,show=5):
    Q,y,V,s=base(r,D); t=r[:,1]-r[:,1].mean(); T=np.ptp(t); F=np.arange(1/pmax,1/pmin,1/(over*T)); o,b=cscan(t,Q,y,V,F,E1,E2); L=[]; oo=o.copy()
    for _ in range(show*3):
        j=oo.argmax(); oo[max(0,j-3):j+4]=0; d,f,n,R,e,res=cfit(t,Q,y,V,F[j],PN[b[j]]); P=1/f; L.append((d,P,R,e,R/greatest(D,P),n,res))
    L.sort(key=lambda z:-z[0]); return (y**2).sum(),len(y)-7,L,o,F,(Q,y,V,s,t)
