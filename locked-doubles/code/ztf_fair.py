"""FAIR TEST on ZTF points: one free rounded shape on both sides; the second side may also lose light by covers and shadows of two egg-shaped parts. fair.py N ..."""
import sys; U_=[int(x) for x in sys.argv[1:]]; sys.argv=['x','0','1']; exec(open('F:/Lopside/ztf/zs.py',encoding='utf8').read().split("if __name__=='__main__'")[0].replace("    # table of brightness by angle","    if RAW: return dict(SS=SS,OO=OO,ang=ang,red=red,jd=jd,la=la,ls=ls,sea=sea,sp=sp,g=g,sg=sg,fid=fid,al=al)\n    # table")); RAW=True
import numba as nb,time; from scipy.optimize import minimize,nnls
s_=open('F:/Lopside/tess/two.py',encoding='utf8').read(); i=s_.index('@nb.njit'); j=s_.index('def fold('); exec(s_[i:j])
@nb.njit(cache=False,fastmath=True)
def pts(ph,S,O,k,a,e,N):
    o=np.zeros(len(ph)); q=np.zeros(1)
    for i in range(len(ph)): q[0]=ph[i]; o[i]=lc2(q,S[i],O[i],k,a,e,N,False)[0][0]
    return o
def rot(V,p): c,s=np.cos(p),np.sin(p); return np.c_[c*V[:,0]+s*V[:,1],-s*V[:,0]+c*V[:,1],V[:,2]]
def grid(n): i=np.arange(n)+.5; z=1-2*i/n; p=np.pi*(1+5**.5)*i; return np.c_[np.sqrt(1-z*z)*np.cos(p),np.sqrt(1-z*z)*np.sin(p),z]
def mat(S,O,ph,G): mu=np.maximum(rot(O,ph)@G.T,0); m0=np.maximum(rot(S,ph)@G.T,0); return mu*m0*(.1+1/np.maximum(mu+m0,1e-9))
def fit(M,G,ly,w,X,it=25,clo=30.,x0=None):
    """free shape (areas >= 0) in log light; zero points taken out by projection; linear steps round the data, then Gauss-Newton with halving. Keeps the best."""
    n=M.shape[1]; Q,_=np.linalg.qr(X*w[:,None]); P=lambda A:A-Q@(Q.T@A); one_=np.full((1,n),1./n)
    def cost(x): r=P((ly-np.log(np.maximum(M@x,1e-12)))*w); return (r**2).sum()+(clo*np.linalg.norm(x@G)/x.sum()*n)**2,r
    def solve(D,b): return nnls(np.r_[P(M/D[:,None]*w[:,None]),clo*G.T,3*one_],np.r_[P(b*w),0,0,0,3.],maxiter=60000)[0]
    x=np.ones(n) if x0 is None else x0*n/x0.sum(); best,r=cost(x)
    for k in range(3 if it<10 else 12): # zero points from the present light, light from the data
        l=np.log(np.maximum(M@x,1e-12)); c=np.linalg.lstsq(X*w[:,None],(ly-l)*w,rcond=None)[0]; D=np.exp(ly-X@c); xn=solve(D,np.ones(len(ly))); xn=xn*n/max(xn.sum(),1e-9); z,rn=cost(xn)
        if z>=best: break
        d=best-z; x,best,r=xn,z,rn
        if d<.5: break
    for k in range(it):
        F=np.maximum(M@x,1e-12); xn=solve(F,ly-np.log(F)+1); t=1.; z,rn=cost(xn)
        while t>.01 and z>best: t/=2; z,rn=cost(x+t*(xn-x))
        if z>=best: break
        x=x+t*(xn-x); d=best-z; best,r=z,rn
        if d<.05: break
    x=x*n/x.sum(); c=np.linalg.lstsq(X*w[:,None],(ly-np.log(np.maximum(M@x,1e-12)))*w,rcond=None)[0]; return best,x,c,r
def test(u,SH,verb=True,ng=300):
    d=one(u,SH); g=d['g']; J=(g[0][:,None,None]*g[2][:,:2,None]*g[2][:,None,:2]).sum(0); w_,V=np.linalg.eigh(J); ax=np.arctan2(V[1,1],V[0,1]); jd=d['jd']; q=.4*np.log(10); e=np.hypot(.65*d['sg'],.025); GR=np.unique(np.c_[d['sea'],d['fid']],axis=0); X=np.c_[np.array([((d['sea']==a)&(d['fid']==b)).astype(float) for a,b in GR]).T,np.radians(d['al'])]; TT=(jd-2457200)/(jd.max()-2457200); G=grid(ng); S,O=d['SS'],d['OO']
    # spin period and start: from the published shape, then robust cut of wild points
    def conv(p): a_=d['ang']+2*np.pi*(p[0]+p[1]*TT); B_=lambda v:np.ascontiguousarray(rot(v,a_)); m=np.log(np.maximum(L_.light(*g,B_(S),B_(O),.1)[0],1e-9)); y=-q*d['red']-m; c=np.linalg.lstsq(X/e[:,None],y/e,rcond=None)[0]; r=(y-X@c)/q; 
    # dummy
    def lin(y,W0):
        W=W0
        for _ in range(6): c=np.linalg.lstsq(X*W[:,None],y*W,rcond=None)[0]; r=y-X@c; W=W0/np.sqrt(1+(r/.1)**2)
        return r
    def cv(p): a_=d['ang']+2*np.pi*(p[0]+p[1]*TT); B_=lambda v:np.ascontiguousarray(rot(v,a_)); return lin(d['red']+2.5*np.log10(np.maximum(L_.light(*g,B_(S),B_(O),.1)[0],1e-9)),1/np.hypot(d['sg'],.04))
    ct=lambda p:np.sum(np.log1p((cv(p)/.1)**2)); b=min((ct((x,y)),x,y) for x in np.linspace(-.1,.1,9) for y in np.linspace(-.1,.1,9)); m=minimize(ct,b[1:],method='Nelder-Mead',options=dict(maxiter=60,initial_simplex=[[b[1],b[2]],[b[1]+.02,b[2]],[b[1],b[2]+.02]])).x; ph=d['ang']+2*np.pi*(m[0]+m[1]*TT)
    ly=-q*d['red']; w=1/(q*e); M=mat(S,O,ph,G); C0,x0,c0,r0=fit(M,G,ly,w,X); keep=abs(r0)<7; 
    if (~keep).sum()>0: M,ly,w,X,ph,S,O=M[keep],ly[keep],w[keep],X[keep],ph[keep],S[keep],O[keep]; C0,x0,c0,r0=fit(M,G,ly,w,X)
    rng=None
    def loss(p,N=16): k,a,el,sh=p; f=pts(ph+ax-sh,S,O,k,a,el,N); f0=pts(ph+ax-sh,S,O,k,1e4,el,N); return np.log(np.maximum(f,1e-9)/np.maximum(f0,1e-9))
    def cst(p):
        k,a,el,sh=p
        if not(.2<k<=1 and .45<el<=1 and a<9) or a<(1/(1+k**3))**(1/3)*el**(-2/3)*(1+k)*.98: return 1e6
        return fit(M,G,ly-loss(p),w,X,it=5,x0=x0+.02)[0]
    def best(s0,starts,nf): 
        B=[]
        for k,a,el in starts: r=minimize(cst,[k,a,el,s0],method='Nelder-Mead',options=dict(maxfev=nf,initial_simplex=np.array([[k,a,el,s0]]+[[k,a,el,s0]+np.eye(4)[j]*z for j,z in enumerate((-.12,.5,-.08,.06))]))); B.append((r.fun,*r.x))
        return min(B)
    P=d['sp']['P']; t0=time.time(); b=min(best(s0,[(.8,2.6,.8),(.75,4.2,.8)],45) for s0 in(0.,np.pi)); C1=fit(M,G,ly-loss(b[1:],24),w,X,x0=x0+.02)[0]; W=[]
    for t in np.radians([30,55,80,100,125,150]): W.append(C0-min(cst([*b[1:4],b[4]+t]),C0)); 
    lo=loss(b[1:],24)*-1.0857; k,a,el=b[1:4]; out=dict(u=u,P=P,n=len(ly),cut=int((~keep).sum()),C0=C0,C1=min(b[0],C1),gain=C0-min(b[0],C1),wrong=max(W),k=k,a=a,el=el,sh=np.degrees(b[4])%180,touch=(1/(1+k**3))**(1/3)*el**(-2/3)*(1+k),rho=3*np.pi*a**3/(6.674e-11*(P*3600)**2)/1000,inl=int((lo>.08).sum()),nights=len(np.unique(np.floor(jd[keep][lo>.08]))))
    if verb: print('%6d P %6.2f n %3d (-%d) | no covers %.0f, covers %.0f, GAIN %.0f, wrong phase %.0f | ratio %.2f dist %.2f (touch %.2f) turn %3.0f density %.2f | points in loss %d, nights %d | %.0f s'%(u,P,out['n'],out['cut'],C0,out['C1'],out['gain'],out['wrong'],k,a,out['touch'],out['sh'],out['rho'],out['inl'],out['nights'],time.time()-t0),flush=True)
    return out
if __name__=='__main__':
    SH={s:pickle.load(open(f'F:/Lopside/{s}.pkl','rb')) for s in {W_[u]['src'] for u in U_}}
    for u in U_: test(u,SH)
