"""convex body, any shape: joint Gauss-Newton in log light with NNLS (areas >= 0) and free zero points solved together"""
from z3 import *
def grid(n): i=np.arange(n)+.5; z=1-2*i/n; p=np.pi*(1+5**.5)*i; return np.c_[np.sqrt(1-z*z)*np.cos(p),np.sqrt(1-z*z)*np.sin(p),z]
def mat(d,G): mu=np.maximum(rot(d['O'],d['ph'])@G.T,0); m0=np.maximum(rot(d['S'],d['ph'])@G.T,0); return mu*m0*(.1+1/np.maximum(mu+m0,1e-9))
def blocks(D,Z=None,ok=None):
    B=[]
    for j,d in enumerate(D): B.append((d,np.log(d['y']),d['e']/d['y'],np.zeros((len(d['y']),0)) if j==0 else (np.ones((len(d['y']),1)) if d['al'] is None else np.c_[np.ones(len(d['y'])),d['al']-.3])))
    if Z is not None: s=slice(None) if ok is None else ok; q=.4*np.log(10); zz=dict(O=Z['O'][s],S=Z['S'][s],ph=Z['ph'][s]); X=Z['X'][s]; X=X[:,(abs(X).sum(0)>0)]; B.append((zz,-q*Z['mag'][s],q*Z['em'][s],X))
    return B
def fit(B,x0=None,n=1200,it=40,clo=30.,verb=False):
    G=grid(n); M=[mat(b[0],G) for b in B]; nc=[b[3].shape[1] for b in B]; o=np.cumsum([0]+nc); K=o[-1]; x=np.ones(n) if x0 is None else x0.copy(); c=np.zeros(K); ly=np.concatenate([b[1] for b in B]); w=1/np.concatenate([b[2] for b in B]); X=np.zeros((len(ly),K)); r0=0; MM=np.concatenate(M)
    for j,b in enumerate(B): X[r0:r0+len(b[1]),o[j]:o[j+1]]=b[3]; r0+=len(b[1])
    x*=np.exp((ly-np.log(MM@x))[:len(B[0][1])].mean()); f=lambda x,c: (ly-np.log(np.maximum(MM@x,1e-12))-X@c)*w; 
    if K: c=np.linalg.lstsq(X*w[:,None],(ly-np.log(MM@x))*w,rcond=None)[0]
    cost=lambda x,c:(f(x,c)**2).sum()+(clo*np.linalg.norm(x@G)*1.)**2; best=cost(x,c); H=[best]
    for k in range(it):
        F=MM@x; A=np.c_[MM/F[:,None],X,-X]*w[:,None]; b=(ly-np.log(F)+1)*w; s,_=nnls(np.r_[A,np.c_[clo*G.T,np.zeros((3,2*K))]],np.r_[b,0,0,0],maxiter=60000); xn=s[:n]; cn=s[n:n+K]-s[n+K:]; t=1.
        while t>.01 and cost(x+t*(xn-x),c+t*(cn-c))>best: t/=2
        if t<=.01: break
        x,c=x+t*(xn-x),c+t*(cn-c); nb_=cost(x,c); H.append(nb_)
        if best-nb_<.02: best=nb_; break
        best=nb_
    r=f(x,c); k=np.cumsum([0]+[len(b[1]) for b in B]); return x,c,[float((r[k[j]:k[j+1]]**2).sum()) for j in range(len(B))],[r[k[j]:k[j+1]] for j in range(len(B))],G,H
def setup(n,m):
    _,edge,obl=CASES[n]; sp,h,D=sets(n,m,edge,obl); Z=zset(n,m); Z['em']=np.hypot(.65*Z['z']['sigmapsf'],.025); Z['P']=np.linalg.pinv(Z['X']/Z['em'][:,None]); return sp,h,D,Z,Z['z']['sea']==(0 if n==16941 else 2)
def onlyzp(Z,s,m):
    """residual/err of ZTF subset s for a given light m, only zero points per filter and one slope free"""
    X=np.c_[Z['z']['fid'][s]==1,Z['z']['fid'][s]==2,Z['al'][s]-.25].astype(float); y=Z['mag'][s]+2.5*np.log10(m); w=1/Z['em'][s]; q=np.linalg.lstsq(X*w[:,None],y*w,rcond=None)[0]; return y-X@q
