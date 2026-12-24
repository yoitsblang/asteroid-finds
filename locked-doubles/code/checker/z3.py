"""TESS edge-on + TESS oblique + Gaia + ZTF (all seasons) : pair of each kind and free convex body.  python z3.py N MODEL TAG mode [g...]"""
from zt import *; import time
from scipy.optimize import minimize
FL=.05
def zset(n,m,seasons=None):
    sp,z=zload(n,m); w=np.ones(len(z['jd']),bool) if seasons is None else np.isin(z['sea'],seasons); z={k:v[w] for k,v in z.items()}; g=z['sea']*10+z['fid'].astype(int); u=np.unique(g); X=np.c_[tuple((g==q).astype(float) for q in u)+(z['al']-.25,np.exp(-z['al']/.07))]; e=np.hypot(z['sigmapsf'],FL); return dict(S=z['S'],O=z['O'],ph=z['ph'],mag=z['red'],em=e,X=X,al=z['al'],z=z,P=np.linalg.pinv(X/e[:,None]))
def zres(Z,m,ok=None):
    """best zero points and slope for given model light; returns coefficients, residual in mag"""
    y=Z['mag']+2.5*np.log10(np.maximum(m,1e-9)); w=1/Z['em'] if ok is None else ok/Z['em']; x=np.linalg.lstsq(Z['X']*w[:,None],y*w,rcond=None)[0] if ok is not None else Z['P']@(y/Z['em']); return x,y-Z['X']@x
def chiz(p,D,Z,ok,N,g,full=False):
    c=PF.chi(p,D,N,g,full); 
    if not full and c>=1e7: return c
    q=np.array(p,float); 
    if g is not None: q[1]=g
    L=PF.light(q,[Z],N,None)[0][0]; x,r=zres(Z,L,ok); cz=((r*ok/Z['em'])**2).sum(); return (c[0],c[1],cz,r,x) if full else c+cz
def pairrun(D,Z,ok,x0s,g,TL,N=18):
    t0=time.time(); best=(1e9,None)
    for x0 in x0s:
        x0=np.array(x0,float); st=np.array((.06,.15,-.06,-.06,-.06,-.06,.05,1.5,1.5)); r=minimize(chiz,x0,args=(D,Z,ok,N,g),method='Nelder-Mead',options=dict(maxfev=400,initial_simplex=np.r_[[x0],[x0+np.eye(9)[j]*z for j,z in enumerate(st)]])); best=min(best,(r.fun,r.x),key=lambda q:q[0])
        if time.time()-t0>TL*.6: break
    while time.time()-t0<TL:
        x0=best[1]; r=minimize(chiz,x0,args=(D,Z,ok,N,g),method='Nelder-Mead',options=dict(maxfev=500,initial_simplex=np.r_[[x0],[x0+np.eye(9)[j]*z for j,z in enumerate(st*.7)]])); d=best[0]-r.fun; best=min(best,(r.fun,r.x),key=lambda q:q[0])
        if d<.5: break
    return best
def convexz(D,Z,ok,n=1200,iters=60,verbose=True,TL=100,x0=None):
    i=np.arange(n)+.5; zz=1-2*i/n; p=np.pi*(1+5**.5)*i; G=np.c_[np.sqrt(1-zz*zz)*np.cos(p),np.sqrt(1-zz*zz)*np.sin(p),zz]; Ms=[]
    for d in D+[Z]: mu=np.maximum(rot(d['O'],d['ph'])@G.T,0); m0=np.maximum(rot(d['S'],d['ph'])@G.T,0); Ms.append(mu*m0*(.1+1/np.maximum(mu+m0,1e-9)))
    MZ=Ms[-1]; w=ok/Z['em']; nD=len(D); sc=[1.]*nD; sl=0.; x=nnls(np.r_[Ms[0]/D[0]['e'][:,None],30*G.T],np.r_[D[0]['y']/D[0]['e'],0,0,0],maxiter=20000)[0]; hist=[]; t0=time.time(); 
    for it in range(iters):
        ch=[]; x=x*(Ms[0]@x*D[0]['y']/D[0]['e']**2).sum()/((Ms[0]@x)**2/D[0]['e']**2).sum()
        for j,d in enumerate(D):
            m=Ms[j]@x; w1=1/d['e']
            if d['al'] is not None: X=np.c_[m,-m*(d['al']-.3)]; q=np.linalg.lstsq(X*w1[:,None],d['y']*w1,rcond=None)[0]; s_=q[0]; sl=np.clip(q[1]/q[0],-3,3); pr=X@q
            else: s_=(m*d['y']*w1*w1).sum()/(m*m*w1*w1).sum(); pr=s_*m
            sc[j]=s_ if j else s_; ch.append((((d['y']-pr)/d['e'])**2).sum()); d['cx']=pr
        s0=sc[0]; m=MZ@x; cx,r=zres(Z,m,ok); cz=((r*w)**2).sum(); hist.append(sum(ch)+cz)
        if it>8 and abs(hist[-1]-hist[-2])<.05 or time.time()-t0>TL: break
        A=[];b=[]
        for j,d in enumerate(D): f=sc[j]*(np.exp(-sl*(d['al']-.3)) if d['al'] is not None else 1.); f=np.broadcast_to(f,d['y'].shape); A.append(Ms[j]*(f/d['e'])[:,None]); b.append(d['y']/d['e'])
        f=10**(-.4*(Z['X']@cx)); y=10**(-.4*Z['mag']); lin=1/(.4*np.log(10)*np.maximum(m*f,1e-9))   # d mag = d flux / flux
        A.append(MZ*(f*lin*w)[:,None]); b.append((m*f*0+m*f+ (m*f)*(.4*np.log(10))*(-r))*lin*w)
        x,_=nnls(np.r_[np.concatenate(A),30*G.T*s0],np.r_[np.concatenate(b),0,0,0],maxiter=20000)
    if verbose: print('     iterations',len(hist),'chi2 path',np.round(hist[:3]),'...',np.round(hist[-3:],1))
    return ch,cz,r,x,G,hist
if __name__=='__main__':
    n,m,tag,mode=int(sys.argv[1]),int(sys.argv[2]),sys.argv[3],sys.argv[4]; _,edge,obl=CASES[n]; sp,h,D=sets(n,m,edge,obl); Z=zset(n,m); ok=np.ones(len(Z['mag'])); se=Z['z']['sea']; es=0 if n==16941 else 2; ed=se==es
    if mode=='zero':
        F=pickle.load(open(f'F:/Lopside/referee/tess/{MOD[n][1]}.pkl','rb'))
        for g,p,ch,a,pr in F:
            gg=None if g<0 else g; c,_,cz,r,x=chiz(p,D,Z,ok,30,gg,True); q=(r/Z['em'])**2; print('g',g,'TESS+Gaia',round(sum(c)),'ZTF not refitted %.0f of %d (edge-on season %.0f of %d; with a zero point of its own)'%(cz,len(r),q[ed].sum(),ed.sum()),'>4.5 sigma:',(q>20).sum(),'slope %.2f surge %.2f'%(x[-2],x[-1]))
