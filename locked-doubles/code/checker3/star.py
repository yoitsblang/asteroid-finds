"""star-shaped body (or several), radius = exp(sum a_lm Y_lm) on a cube map; facets of an icosphere; hiding and shadow by marching from facet centres; soft edge"""
import sys; sys.path.insert(0,'F:/Lopside/referee3'); import numpy as np,numba as nb; from scipy.special import sph_harm_y
def ico(n):
    p=(1+5**.5)/2; v=[(-1,p,0),(1,p,0),(-1,-p,0),(1,-p,0),(0,-1,p),(0,1,p),(0,-1,-p),(0,1,-p),(p,0,-1),(p,0,1),(-p,0,-1),(-p,0,1)]; v=[np.array(q)/np.linalg.norm(q) for q in v]
    f=[(0,11,5),(0,5,1),(0,1,7),(0,7,10),(0,10,11),(1,5,9),(5,11,4),(11,10,2),(10,7,6),(7,1,8),(3,9,4),(3,4,2),(3,2,6),(3,6,8),(3,8,9),(4,9,5),(2,4,11),(6,2,10),(8,6,7),(9,8,1)]
    for _ in range(n):
        c={}; g=[]
        def m(a,b):
            k=(min(a,b),max(a,b))
            if k not in c: q=v[a]+v[b]; v.append(q/np.linalg.norm(q)); c[k]=len(v)-1
            return c[k]
        for a,b,d in f: x,y,z=m(a,b),m(b,d),m(d,a); g+=[(a,x,z),(b,y,x),(d,z,y),(x,y,z)]
        f=g
    return np.array(v),np.array(f)
def Ylm(D,L):
    th=np.arccos(np.clip(D[:,2],-1,1)); ph=np.arctan2(D[:,1],D[:,0]); O=[]
    for l in range(L+1):
        for m in range(l+1):
            y=sph_harm_y(l,m,th,ph); O.append(y.real*(1 if m==0 else 2**.5)*3.5449/ (1))
            if m: O.append(y.imag*2**.5*3.5449)
    return np.array(O).T
NC=36
def cubedirs():
    D=[]
    for f in range(6):
        for i in range(NC+1):
            for j in range(NC+1):
                a,b=2*i/NC-1,2*j/NC-1; D.append([(1,a,b),(-1,a,b),(a,1,b),(a,-1,b),(a,b,1),(a,b,-1)][f])
    D=np.array(D,float); return D/np.linalg.norm(D,axis=1)[:,None]
CD=cubedirs()
@nb.njit(fastmath=True,inline='always')
def rad(M,x,y,z):
    ax,ay,az=abs(x),abs(y),abs(z)
    if ax>=ay and ax>=az: f=0 if x>0 else 1; a=y/ax; b=z/ax
    elif ay>=az: f=2 if y>0 else 3; a=x/ay; b=z/ay
    else: f=4 if z>0 else 5; a=x/az; b=y/az
    u=(a+1)*.5*NC; v=(b+1)*.5*NC; i=min(int(u),NC-1); j=min(int(v),NC-1); u-=i; v-=j
    return (M[f,i,j]*(1-u)+M[f,i+1,j]*u)*(1-v)+(M[f,i,j+1]*(1-u)+M[f,i+1,j+1]*u)*v
@nb.njit(fastmath=True)
def vis(M,Rx,C,px,py,pz,dx,dy,dz,own,soft,step):
    """soft visibility along direction d from point p on body own"""
    v=1.
    for k in range(M.shape[0]):
        qx,qy,qz=px-C[k,0],py-C[k,1],pz-C[k,2]; b=qx*dx+qy*dy+qz*dz; h2=qx*qx+qy*qy+qz*qz-b*b; R2=Rx[k]*Rx[k]
        if h2>=R2: continue
        w=np.sqrt(R2-h2); t1=-b+w
        if t1<=0: continue
        t=max(0.,-b-w)
        if k==own: t=max(t,step*.8)
        cl=1e9
        while t<t1:
            x,y,z=qx+t*dx,qy+t*dy,qz+t*dz; r=np.sqrt(x*x+y*y+z*z)+1e-9; R=rad(M[k],x,y,z); c=(r-R)
            if k==own: c=c/min(1.,t/(6*step))   # near the start the clearance is naturally small
            if c<cl: cl=c
            if cl<-soft: return 0.
            t+=max(step*.5,min(.5*abs(r-R),3*step)) 
        s=.5+.5*cl/soft; v*=0. if s<0 else 1. if s>1 else s
        if v==0: return 0.
    return v
@nb.njit(fastmath=True,cache=True)
def lightc(P,N,A,own,M,Rx,C,E,S,c,soft,step,need):
    out=np.zeros(len(E))
    for i in range(len(E)):
        e0,e1,e2=E[i]; s0,s1,s2=S[i]; t=0.
        for f in range(len(P)):
            m=N[f,0]*e0+N[f,1]*e1+N[f,2]*e2
            if m<=0: continue
            m0=N[f,0]*s0+N[f,1]*s1+N[f,2]*s2
            if m0<=0: continue
            w=A[f]*m*m0*((1-c)/(m+m0)+c)
            if need[f]:
                w*=vis(M,Rx,C,P[f,0],P[f,1],P[f,2],e0,e1,e2,own[f],soft,step)
                if w>0: w*=vis(M,Rx,C,P[f,0],P[f,1],P[f,2],s0,s1,s2,own[f],soft,step)
            t+=w
        out[i]=t
    return out
class Star:
    def __init__(s,L,K=1,n=3):
        s.v,s.f=ico(n); s.Yv=Ylm(s.v,L); s.Yc=Ylm(CD,L); s.K=K; s.nl=s.Yv.shape[1]; s.own=np.repeat(np.arange(K),len(s.f)); s.soft=.012; s.step=.05
        s.deg=np.array([l for l in range(L+1) for m in range(2*l+1)])
    def geo(s,coef,C):
        P=[];N=[];A=[];M=[];Rx=[]
        for k in range(s.K):
            r=np.exp(np.clip(s.Yv@coef[k],-6,2)); v=s.v*r[:,None]; a,b,c=v[s.f[:,0]],v[s.f[:,1]],v[s.f[:,2]]; cr=np.cross(b-a,c-a)/2; ar=np.linalg.norm(cr,axis=1)+1e-15; P.append((a+b+c)/3+C[k]); N.append(cr/ar[:,None]); A.append(ar); R=np.exp(np.clip(s.Yc@coef[k],-6,2)); M.append(R.reshape(6,NC+1,NC+1)); Rx.append(max(R.max(),r.max())*1.001)
        return np.vstack(P),np.vstack(N),np.concatenate(A),np.array(M),np.array(Rx)
    def __call__(s,coef,C,E,S,c):
        coef=np.atleast_2d(coef); P,N,A,M,Rx=s.geo(coef,C); 
        # facets on the convex hull never need tests
        from scipy.spatial import ConvexHull
        try: q=np.concatenate([s.v*np.exp(np.clip(s.Yv@coef[k],-6,2))[:,None]+C[k] for k in range(s.K)]); H=ConvexHull(q).equations; need=((P@H[:,:3].T+H[:,3]).max(1)<-1e-3)
        except Exception: need=np.ones(len(P),bool)
        sc=Rx.max(); return lightc(P,N,A,s.own,M,Rx,C,E,S,c,s.soft*sc,s.step*sc,need)
    def volume(s,coef,k=0): r=np.exp(s.Yv@coef); v=s.v*r[:,None]; a,b,c=v[s.f[:,0]],v[s.f[:,1]],v[s.f[:,2]]; return (a*np.cross(b,c)).sum()/6
if __name__=='__main__':
    import time; from ren import flux,disc
    s=Star(8); D=s.v
    # ellipsoid check and concave check: two balls overlapping (star-shaped from the middle)
    def ell(D,a,b,c): return 1/np.sqrt((D[:,0]/a)**2+(D[:,1]/b)**2+(D[:,2]/c)**2)
    co=np.linalg.lstsq(s.Yv,np.log(ell(D,1.,.6,.5)),rcond=None)[0]; rng=np.random.default_rng(2); E=rng.normal(size=(930,3)); E/=np.linalg.norm(E,axis=1)[:,None]; S=E+rng.normal(size=E.shape)*.2; S/=np.linalg.norm(S,axis=1)[:,None]
    s(co,np.zeros((1,3)),E[:2],S[:2],.1); t=time.time(); f=s(co,np.zeros((1,3)),E,S,.1); print('convex %.0f ms'%((time.time()-t)*1e3)); g=flux(np.zeros((1,3)),np.array([[1.,.6,.5]]),np.zeros(1),E,S,.1,disc(2000),np.ones(1)); print('ellipsoid ratio mean %.4f sd %.4f'%((f/g).mean(),(f/g).std()))
    # exact radius map test of the visibility part: two balls radius .55 at +-.5 (waist .23)
    def balls(D,h=.5,r=.55): x=abs(D[:,0]); return x*h+np.sqrt(np.maximum(r*r-h*h*(1-x*x),0))
    class X(Star):
        def geo(s,coef,C):
            r=balls(s.v); v=s.v*r[:,None]; a,b,c=v[s.f[:,0]],v[s.f[:,1]],v[s.f[:,2]]; cr=np.cross(b-a,c-a)/2; ar=np.linalg.norm(cr,axis=1); R=balls(CD); return (a+b+c)/3,cr/ar[:,None],ar,R.reshape(1,6,NC+1,NC+1),np.array([R.max()*1.001])
    for n in (3,4):
        x=X(2,1,n); t=time.time(); P,N,A,M,Rx=x.geo(None,None); need=np.ones(len(P),bool); f=lightc(P,N,A,x.own,M,Rx,np.zeros((1,3)),E,S,.1,x.soft,x.step,need); dt=time.time()-t; g=flux(np.array([[.5,0,0],[-.5,0,0]]),np.full((2,3),.55),np.zeros(2),E,S,.1,disc(3000),np.ones(2)); q=f/g; q/=np.median(q); print('two balls n',n,'%.0f ms'%(dt*1e3),'ratio sd %.4f'%q.std(),'pct',np.percentile(q,[1,5,50,95,99]).round(3))
