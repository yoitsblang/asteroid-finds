import numpy as np,glob,json,sys,os
S0={int(k):v for k,v in json.load(open('F:/Rulers/sizes.json'))['d'].items()}
def dia(n):
    v=S0.get(n)
    if v is None: return 5.
    return v[1] if v[1] else 1329/np.sqrt(.12)*10**(-(v[0] or 14.)/5)
IDX=None
def load(ns):
    ns=set(ns); R={}
    for f in sorted(glob.glob('F:/Moons/rows/*.npy')):
        X=np.load(f); n=X[:,0].astype(int)
        for k in ns-set(R):
            m=n==k
            if m.any(): R[k]=X[m]
    return R
def amax(D,P,rho=2.): # my own: spheres, D^2=d1^2+d2^2, total mass from the two volumes
    q=np.linspace(.05,1,200); d1=D/np.sqrt(1+q*q); M=rho*1e12*np.pi/6*d1**3*(1+q**3); G=6.6743e-11; a=(G*M*(P*86400)**2/4/np.pi**2)**(1/3)/1e3; f=q*q/(1+q*q)-q**3/(1+q**3); return (a*f).max(),a.mean()
_r=np.random.default_rng(3); z=_r.normal(size=(500,3)); PO=z/np.linalg.norm(z,axis=1)[:,None]
def frame(n):
    h=np.eye(3)[np.argmin(abs(n))]; a=np.cross(n,h); a/=np.linalg.norm(a); return a,np.cross(n,a)
AB=np.array([np.r_[frame(p)] for p in PO])  # m x 6 (a,b)
def prep(r,noise='mine',shift=True):
    D=r[0,3]*0+dia(int(r[0,0])); 
    if noise=='mine': s=np.sqrt(r[:,2]+r[:,3]*.3+.25**2)
    else: p=(1.18,.43,.0249,.196) if D<30 else (1.12,.24,.0243,.156); s=np.sqrt(p[0]**2*r[:,2]+p[1]**2*r[:,3]+(p[2]*D*r[:,4])**2+p[3]**2)
    A=r[:,8:15 if shift else 14]/s[:,None]; A=A/np.linalg.norm(A,axis=0); U,sv,_=np.linalg.svd(A,full_matrices=False); U=U[:,sv>1e-9*sv[0]]; y=r[:,7]/s; y=y-U@(U.T@y); V=r[:,19:22]*(r[:,4]/s)[:,None]; t=r[:,1]-r[:,1].mean(); return D,U,y,V,t
def scan(U,y,V,t,F,chunk=1500,ell=True):
    """fall of chi2 for ellipse (6) and circle (4) for each frequency"""
    oe=np.zeros(len(F)); oc=np.zeros(len(F)); jp=np.zeros(len(F),int); a=AB[:,:3]; b=AB[:,3:]; u=np.c_[a,b]; v=np.c_[b,-a]
    uu=np.einsum('pi,pj->pij',u,u).reshape(len(u),36); uv=np.einsum('pi,pj->pij',u,v).reshape(len(u),36); vv=np.einsum('pi,pj->pij',v,v).reshape(len(u),36)
    for i in range(0,len(F),chunk):
        f=F[i:i+chunk]; w=2*np.pi*np.outer(f,t); C=np.concatenate([np.cos(w)[:,:,None]*V,np.sin(w)[:,:,None]*V],2); H=np.einsum('nq,fna->fqa',U,C,optimize=True); C=C-np.einsum('nq,fqa->fna',U,H,optimize=True); G=np.einsum('fna,fnb->fab',C,C,optimize=True); g=np.einsum('fna,n->fa',C,y,optimize=True)
        if ell:
            tr=np.trace(G,axis1=1,axis2=2)/6; ev,E=np.linalg.eigh(G); q=np.einsum('fab,fa->fb',E,g); ok=ev>3e-3*tr[:,None]; oe[i:i+chunk]=np.where(ok,q*q/np.where(ok,ev,1),0).sum(1)
        Gf=G.reshape(len(f),36); A11=Gf@uu.T; A12=Gf@uv.T; A22=Gf@vv.T; b1=g@u.T; b2=g@v.T; d=A11*A22-A12**2; ok=d>1e-6*A11*A22; z=np.where(ok,(A22*b1**2-2*A12*b1*b2+A11*b2**2)/np.where(ok,d,1),0); k=z.argmax(1); oc[i:i+chunk]=z[np.arange(len(f)),k]; jp[i:i+chunk]=k
    return oe,oc,jp
def circ(U,y,V,t,f,n):
    a,b=frame(n); c,s=np.cos(2*np.pi*f*t)[:,None],np.sin(2*np.pi*f*t)[:,None]; X=np.c_[(V@a)*c[:,0]+(V@b)*s[:,0],(V@b)*c[:,0]-(V@a)*s[:,0]]; X=X-U@(U.T@X); x,*_=np.linalg.lstsq(X,y,rcond=None); e=y-X@x; return (y@y)-(e@e),np.hypot(*x),e,x,X
def refine(U,y,V,t,f,n,T):
    best=circ(U,y,V,t,f,n)[0]; rg=np.random.default_rng(1); sf,sn=.15/T,.15
    for it in range(5):
        for _ in range(60):
            f2=f+rg.normal()*sf; n2=n+rg.normal(size=3)*sn; n2/=np.linalg.norm(n2); c=circ(U,y,V,t,f2,n2)[0]
            if c>best: best,f,n=c,f2,n2
        sf*=.5; sn*=.5
    return best,f,n
def peaks(U,y,V,t,D,F,o,jp,T,m=12,lim=1.5):
    L=[]; oo=o.copy(); dF=F[1]-F[0]; w=int(np.ceil(1/T/dF))
    for _ in range(m):
        j=oo.argmax(); oo[max(0,j-w):j+w+1]=0; d,f,n=refine(U,y,V,t,F[j],PO[jp[j]],T); R=circ(U,y,V,t,f,n)[1]
        if f>0 and R<lim*amax(D,1/f)[0]: L.append((d,1/f,R,R/amax(D,1/f)[0],n))
    L.sort(key=lambda x:-x[0]); S=[]
    for x in L:
        if all(abs(1/x[1]-1/q[1])*T>.8 for q in S): S.append(x)
    return S
def visits(r): return np.cumsum(np.r_[0,np.diff(r[:,1])>3])
def shuffle(y,g,rng):
    ids=rng.permutation(g[-1]+1); return np.concatenate([y[g==k] for k in ids])
