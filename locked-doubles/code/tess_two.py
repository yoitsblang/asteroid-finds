import sys; f0=sys.argv[1]; sys.argv=['x']; src=open('F:/Lopside/tess/ecl2.py',encoding='utf8').read().split("cache={}")[0]; exec(src); import numba as nb; from scipy.optimize import minimize
@nb.njit(cache=False,fastmath=True)
def hit(p,d,c,A,B,C):
    x,y,z=(p[0]-c)/A,p[1]/B,p[2]/C; u,v,w=d[0]/A,d[1]/B,d[2]/C; a=u*u+v*v+w*w; b=x*u+y*v+z*w; q=b*b-a*(x*x+y*y+z*z-1)
    return -1e9 if q<0 else (-b+np.sqrt(q))/a
@nb.njit(cache=False,fastmath=True)
def lc2(ph,Se,Oe,k,a,e,N,full):
    """bodies on the x axis of the turning frame; Se,Oe: directions for turn 0 (rotated by -ph); returns light and mean x of the light"""
    r1=(1/(1+k**3))**(1/3); r2=k*r1; A1=r1*e**(-2/3); B1=A1*e; A2=r2*e**(-2/3); B2=A2*e; c1=-a*k**3/(1+k**3); c2=a/(1+k**3); out=np.zeros(len(ph)); X=np.zeros(len(ph)); Y=np.zeros(len(ph)); o=np.zeros(3); s=np.zeros(3); p=np.zeros(3); h=np.zeros(3)
    for i in range(len(ph)):
        cc,ss=np.cos(ph[i]),np.sin(ph[i]); o[0]=cc*Oe[0]+ss*Oe[1]; o[1]=-ss*Oe[0]+cc*Oe[1]; o[2]=Oe[2]; s[0]=cc*Se[0]+ss*Se[1]; s[1]=-ss*Se[0]+cc*Se[1]; s[2]=Se[2]
        n=np.sqrt(o[0]**2+o[1]**2); u0,u1=-o[1]/n,o[0]/n; v0,v1,v2=-o[2]*u1,o[2]*u0,o[0]*u1-o[1]*u0
        for b in range(2):
            c,A,B=(c1,A1,B1) if b==0 else (c2,A2,B2); cu=c*u0; cv=c*v0; st=2*A/N
            for iu in range(N):
                U=cu-A+(iu+.5)*st
                for iv in range(N):
                    V=cv-A+(iv+.5)*st; p[0]=U*u0+V*v0; p[1]=U*u1+V*v1; p[2]=V*v2; t=hit(p,o,c,A,B,B)
                    if t<-1e8: continue
                    c_,A_,B_=(c2,A2,B2) if b==0 else (c1,A1,B1); t2=hit(p,o,c_,A_,B_,B_)
                    if t2>t: continue
                    h[0]=p[0]+t*o[0]; h[1]=p[1]+t*o[1]; h[2]=p[2]+t*o[2]; g0,g1,g2=(h[0]-c)/A**2,h[1]/B**2,h[2]/B**2; gn=np.sqrt(g0*g0+g1*g1+g2*g2); m=(g0*o[0]+g1*o[1]+g2*o[2])/gn; m0=(g0*s[0]+g1*s[1]+g2*s[2])/gn
                    if m0<=0 or m<=0: continue
                    if hit(h,s,c_,A_,B_,B_)>0: continue
                    w=st*st*m0*(.1+1/(m+m0)); out[i]+=w; X[i]+=w*h[0]; Y[i]+=w*h[1]
        X[i]/=out[i]; Y[i]/=out[i]
    return out,X,Y
def fold(f,nb_=100):
    u=int(f.split('_')[0]); l=B[u]; S=pickle.load(open(f'F:/Lopside/{l["src"]}.pkl','rb')); aid=[a for a,n in A.items() if n==u][0]; sp=spin(S[0][(aid,l['model'])]); g=L_.shape(facets(S[1][(aid,l['model'])])); M=L_.frame(sp['lam'],sp['bet']); L=pickle.load(open(f'F:/Lopside/tess/lc/{f}.pkl','rb')); t,y,w=prep(L); j0,j1=t.min()-1,t.max()+2; s=vec(u,'500@10',j0,j1); o=vec(u,'500@399',j0,j1); un=lambda v:v/np.linalg.norm(v,axis=1)[:,None]; I=lambda v:un(np.c_[[np.interp(t,v[:,0],-un(v[:,1:])[:,k]) for k in range(3)]].T); SS,OO=I(s)@M,I(o)@M
    a=np.radians(sp['phi0'])+2*np.pi*(t-sp['jd0'])/(sp['P']/24); lo=np.arctan2(OO[:,1],OO[:,0]); ls=np.arctan2(SS[:,1],SS[:,0]); q=(a-lo)/2/np.pi%1; T=np.arange(t.min(),t.max()+4,4.); H=np.maximum(0,1-abs(t[:,None]-T)/4)
    bi=(q*nb_).astype(int)%nb_; base=np.ones(len(t)); 
    for _ in range(12):
        z=y/base; Fb=np.array([np.median(z[bi==k]) if (bi==k).sum()>1 else np.nan for k in range(nb_)]); m=Fb[bi]; ok=np.isfinite(m); r=y-base*m; sc=1.4826*np.nanmedian(abs(r)); W=np.where(ok,1/np.sqrt(1+(np.nan_to_num(r)/3/sc)**2),0); C=H*np.nan_to_num(m)[:,None]; x=np.linalg.lstsq(C*W[:,None],y*W,rcond=1e-6)[0]; base=H@x
    r=y/base-m; sg=1.4826*np.nanmedian(abs(r)); nn=np.bincount(bi,minlength=nb_); dl=np.angle(np.exp(1j*(ls-lo))).mean(); la,lsu=np.arcsin(OO[:,2]).mean(),np.arcsin(SS[:,2]).mean(); Oe=np.array([np.cos(la),0,np.sin(la)]); Se=np.array([np.cos(lsu)*np.cos(dl),np.cos(lsu)*np.sin(dl),np.sin(lsu)])
    return dict(q=(np.arange(nb_)+.5)/nb_,F=Fb,e=1.25*sg/np.sqrt(np.maximum(nn,1)),n=nn,Oe=Oe,Se=Se,la=np.degrees(la),ls=np.degrees(lsu),sg=sg,P=sp['P'],l=l,raw=(t,q,y/base,W),dl=np.degrees(dl))
if __name__=='__main__':
    import time; d=fold(f0); ok=np.isfinite(d['F']); ph=2*np.pi*d['q'][ok]; F=d['F'][ok]; e=d['e'][ok]; print(f0,'Earth %.1f Sun %.1f degrees off the equator, Sun-Earth turn %.1f, noise per point %.3f'%(d['la'],d['ls'],d['dl'],d['sg']))
    def tilt(v,z): la=np.arcsin(v[2])+np.radians(z); lo=np.arctan2(v[1],v[0]); return np.array([np.cos(la)*np.cos(lo),np.cos(la)*np.sin(lo),np.sin(la)])
    def model(p,N=26): return lc2(ph-p[3],tilt(d['Se'],p[4]),tilt(d['Oe'],p[4]),p[0],p[1],p[2],N,False)[0]
    def cost(p,N=26,out=False):
        k,a,el,sh,tl=p
        if not(.15<k<=1 and .4<el<=1 and a<14 and abs(tl)<20): return 1e6
        r1=(1/(1+k**3))**(1/3)*el**(-2/3)
        if a<r1*(1+k)*.98: return 1e6
        m=model(p,N); s=(m*F/e**2).sum()/(m*m/e**2).sum(); z=(F-s*m)/e
        return s*m if out else 18*np.log1p((z/4.24)**2).sum()+(tl/5)**2
    t0=time.time(); best=[]; i0=np.argmin(np.where(np.isfinite(F),F,9)); 
    for k in(.45,.7,.95):
        for a in [float(z) for z in os.environ.get('AST','2.4,3.6,5').split(',')]:
            for s0 in(ph[i0],):
                r=minimize(cost,[k,a,.8,s0,0.],method='Nelder-Mead',options=dict(maxiter=260,initial_simplex=np.array([[k,a,.8,s0,0]]+[[k,a,.8,s0,0]+np.eye(5)[j]*z for j,z in enumerate((.12,.6,-.12,.1,2.))]))); best.append((r.fun,*r.x))
        if time.time()-t0>85: break
    best.sort(); n=len(F); 
    for b in best[:5]:
        k,a,el,sh,tl=b[1:]; rho=3*np.pi*a**3/(6.674e-11*(d['P']*3600)**2)/1000; p2=np.linspace(0,2*np.pi,48,endpoint=False); c=0.; O,X,Y=lc2(p2,np.array([1.,0,0]),np.array([1.,0,0]),k,a,el,30,False); print('chi2 %.0f for %d bins | k %.2f, distance %.2f R, long/short %.2f, tilt %+.1f | density %.2f | light centre off the mass centre: %.1f %% of the radius'%(b[0],n,k,a,1/el,tl,rho,100*X.mean()))
    pickle.dump(dict(d={k:v for k,v in d.items()},best=best,fit=cost(best[0][1:],40,True),ok=ok),open(f'F:/Lopside/tess/two_{f0}.pkl','wb')); print('%.0f s'%(time.time()-t0))
