from dip1 import *
from geo2 import geom
import json
from scipy.optimize import least_squares
t,y,N,B,L=raw('2500_42_3_2'); print('points',len(t),'from %.2f to %.2f'%(t[0],t[-1]),'gaps',[(round(t[i],2),round(t[i+1],2)) for i in np.nonzero(np.diff(t)>.1)[0]],'V %.1f'%np.median(L['V'])); D=[448.04,451.62,455.06,458.66,462.10,465.72]
c,m,n=boxz(t,y,1); 
for d in D:
    i=abs(c-d).argmin(); q=(abs(c-d)>.2)&(abs(c-d)<.5)&np.isfinite(m); print('  raw one-turn mean at %.2f: %.3f against %.3f +- %.3f | noise ratio %.2f sky %.0f (median %.0f)'%(d,m[i],np.mean(m[q]) if q.any() else np.nan,np.std(m[q]) if q.any() else np.nan,np.median(N[abs(t-d)<.06])/np.median(N) if (abs(t-d)<.06).any() else np.nan,np.median(B[abs(t-d)<.06]) if (abs(t-d)<.06).any() else np.nan,np.median(B)))
mask=np.zeros(len(t),bool)
for d in D: mask|=abs(t-d)<.13
f,e,s,x=clean(t,y,N,B,24/2.75123,8,2.5,mask=mask); shape=lambda p,t:-p[2]*.5*(np.tanh((t-p[0]+p[1]/2)/.012)-np.tanh((t-p[0]-p[1]/2)/.012)); R=[]
for d in D:
    w=abs(t-d)<.4
    if (abs(t-d)<.06).sum()<5: print(d,'no data'); continue
    b=min((least_squares(lambda p:shape(p,t[w])-e[w],[c0,w0,.08],loss='soft_l1',f_scale=2.5*s,bounds=([d-.2,.03,-.2],[d+.2,.3,.4])) for c0 in np.arange(d-.12,d+.121,.03) for w0 in (.08,.15)),key=lambda r:r.cost); se=np.sqrt(np.diag(np.linalg.pinv(b.jac.T@b.jac)))*s; R.append((b.x[0],se[0])); print('  dip %.3f +- %.3f width %.3f depth %.3f +- %.3f'%(b.x[0],se[0],b.x[1],b.x[2],se[2]))
R=np.array(R); T=R[:,0]; P0=7.04; side=np.round(((T-T[0])/P0)*2).astype(int); X=np.c_[(side%2==0),(side%2==1),side//2].astype(float); X=np.c_[X[:,0],X[:,1],np.floor((T-T[0])/P0+.02)]; w=1/np.hypot(R[:,1],.015); z=np.linalg.lstsq(X*w[:,None],T*w,rcond=None)[0]; cov=np.linalg.inv((X*w[:,None]).T@(X*w[:,None])); print('period from the dips %.3f +- %.3f, split %.3f, misfits'%(z[2],cov[2,2]**.5,((z[1]-z[0])%z[2])/z[2]),np.round(T-X@z,3))
# own Gaia fit of 2500 and 2786: circular passages with errors
from ref import load,prep,frame,circ
for n,j0,j1 in ((2500,2459446,2459468),(2786,2459608,2459636)):
    r=load([n])[n]; Di,U,Y,V,_=prep(r,'his'); lt=1/(r[:,4]*np.pi/180/3.6e6*1.495978707e8)*.0057755183; tm=r[:,1]-lt; t=tm-tm.mean(); T_=np.ptp(t); q={x['n']:x for u in('ps1','ps2') for x in json.load(open('F:/Moons/%s_cv.json'%u))}[n]; p=np.array(q['pole']); p/=np.linalg.norm(p); f=1/q['P']; best=circ(U,Y,V,t,f,p)[0]; rng=np.random.default_rng(0)
    jd=np.arange(j0,j1,.05); A,E=geom(n,jd); De=A-E; l2=np.linalg.norm(De,axis=1)*.0057755183; ch=[]; cur=best; F,P=f,p
    for i in range(6000):
        f2=F+rng.normal()*.02/T_; p2=P+rng.normal(size=3)*.03; p2/=np.linalg.norm(p2); c2,_,_,xx,_=circ(U,Y,V,t,f2,p2)
        if np.log(rng.random())<.5*(c2-cur):
            cur,F,P=c2,f2,p2
        if i>600 and i%15==0:
            _,_,_,xx,_=circ(U,Y,V,t,F,P); a,b=frame(P); o=[1/F]
            for LS in (De,A): LS=LS/np.linalg.norm(LS,axis=1)[:,None]; lon=np.unwrap(np.arctan2(LS@b,LS@a)); th=np.arctan2(xx[1],xx[0])+2*np.pi*F*(jd-l2-tm.mean()); q_=(th-lon)/np.pi; k=np.ceil(q_[0]); o+=[np.interp(k,q_,jd)-2459000,2/np.polyfit(jd,q_,1)[0],np.degrees(np.arcsin(LS[len(LS)//2]@P))]
            ch.append(o)
    ch=np.array(ch); print(n,'circular orbit from Gaia: P %.4f +- %.4f; as seen from the Earth: period %.4f +- %.4f, latitude %.1f +- %.1f, a passage at %.2f +- %.2f (then every half orbit); from the Sun: period %.4f, latitude %.1f +- %.1f, passage %.2f +- %.2f'%(ch[:,0].mean(),ch[:,0].std(),ch[:,2].mean(),ch[:,2].std(),ch[:,3].mean(),ch[:,3].std(),np.median(ch[:,1]),(np.percentile(ch[:,1],84)-np.percentile(ch[:,1],16))/2,ch[:,5].mean(),ch[:,6].mean(),ch[:,6].std(),np.median(ch[:,4]),(np.percentile(ch[:,4],84)-np.percentile(ch[:,4],16))/2))
