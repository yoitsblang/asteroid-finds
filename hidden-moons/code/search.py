"""period search for a turning light centre over the whole mission"""
import numpy as np,numba as nb,sys,json,glob
sys.path.insert(0,'F:/Rulers')
NM=lambda D:(1.18,.43,.0249,.196) if D<30 else (1.12,.24,.0243,.156) if D<60 else (1.48,1.06,.0107,.335)
S0={int(k):v for k,v in json.load(open('F:/Rulers/sizes.json'))['d'].items()}
def dia(n): v=S0.get(n); return 5. if v is None else v[1] if v[1] else 1329/np.sqrt(.12)*10**(-(v[0] or 14.)/5)
def sig(r,D): p=NM(D); return np.sqrt(p[0]**2*r[:,2]+p[1]**2*r[:,3]+(p[2]*D*r[:,4])**2+p[3]**2)
def base(r,D,cut=0.,fixS=False):
    """whitened, orbit and light shift taken out: Q, y, wobble columns (along-scan vector x mas per km / error)"""
    s=sig(r,D); A=r[:,8:15].copy() if not fixS else r[:,8:14].copy(); A/=s[:,None]; A/=np.sqrt((A**2).sum(0))+1e-300; Q,_=np.linalg.qr(A); y=r[:,7]/s; y=y-Q@(Q.T@y); return Q,y,r[:,19:22]*(r[:,4]/s)[:,None],s
@nb.njit(cache=True,fastmath=True)
def scan(t,Q,y,V,f0,df,nf):
    """fall of chi2 for each frequency, 6 free numbers"""
    n=len(t); q=Q.shape[1]; o=np.zeros(nf); C=np.zeros((n,6)); G=np.zeros((6,6)); g=np.zeros(6); H=np.zeros((q,6)); L=np.zeros((6,6)); z=np.zeros(6)
    for k in range(nf):
        w=2*np.pi*(f0+k*df)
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
                G[a,b]=x
        tr=0.
        for a in range(6): tr+=G[a,a]
        chi=0.; bad=False
        for a in range(6):
            for b in range(a+1):
                x=G[a,b]
                for m in range(b): x-=L[a,m]*L[b,m]
                if a==b:
                    if x<=1e-3*tr/6: bad=True; x=1e30
                    L[a,a]=np.sqrt(x)
                else: L[a,b]=x/L[b,b]
            x=g[a]
            for m in range(a): x-=L[a,m]*z[m]
            z[a]=x/L[a,a]; chi+=z[a]*z[a]
        o[k]=chi
    return o
def solve(t,Q,y,V,f):
    c,s=np.cos(2*np.pi*f*t)[:,None],np.sin(2*np.pi*f*t)[:,None]; C=np.c_[V*c,V*s]; C=C-Q@(Q.T@C); x,_,rk,sv=np.linalg.lstsq(C,y,rcond=1e-6); e=y-C@x; cov=np.linalg.pinv(C.T@C,rcond=1e-10); return x,e,cov
def search(r,D,pmin=1.,pmax=400.,over=4):
    Q,y,V,s=base(r,D); t=r[:,1]-r[:,1].mean(); T=np.ptp(t); df=1/(over*T); f0=1/pmax; nf=int((1/pmin-f0)/df)+1; return f0+df*np.arange(nf),scan(t,Q,y,V,f0,df,nf),(Q,y,V,s,t)
def report(n,r,D=None,top=3):
    D=D or dia(n); F,o,(Q,y,V,s,t)=search(r,D); c0=(y**2).sum(); k=[]; oo=o.copy()
    for _ in range(top): j=oo.argmax(); k.append(j); oo[max(0,j-6):j+7]=0
    x,e,c=solve(t,Q,y,V,F[k[0]]); amp=np.sqrt((x**2).sum()/2); return dict(n=n,D=D,N=len(r),G=r[0,17],a=r[0,18],chi0=c0,dof=len(r)-7,drop=o[k[0]],P=1/F[k[0]],amp=amp,A=x,alt=[(round(1/F[j],3),round(o[j],1)) for j in k[1:]],chi1=(e**2).sum())
