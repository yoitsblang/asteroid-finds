"""photometry with a shared-pattern background: each pixel = own level + slope + a few patterns common to its neighbours (from frames when the asteroid is away). bg2.py n s cam ccd P [npc H]"""
import sys; sys.path.insert(0,'F:/Lopside/referee3'); import numpy as np,pickle
n,s,cam,ccd=(int(v) for v in sys.argv[1:5]); P0=float(sys.argv[5]); K=int(sys.argv[6]) if len(sys.argv)>6 else 6; H=float(sys.argv[7]) if len(sys.argv)>7 else .9
z=np.load(f'F:/Lopside/referee3/px_{n}_{s}_{cam}_{ccd}.npz'); Pm=z['P'].astype(np.float64); row,col,s0,x,y,dt=z['row'],z['col'],z['s0'],z['x'],z['y'],float(z['dt']); ok=z['ok']&z['ins']; nf=len(x); L=Pm.shape[1]
st=max(1,int(round(10/1440/dt))); fc=np.arange(st//2,nf-st,st); X,Y=x[fc],y[fc]; 
okz=z['ok'].astype(float); okp=okz[np.clip(s0[:,None]+np.arange(L)[None],0,nf-1)] if len(row)*L<6e7 else None
CS=np.zeros((len(row),L+1)); CN=np.zeros((len(row),L+1),np.float32); 
for i0 in range(0,len(row),2000):
    j_=slice(i0,i0+2000); o_=okz[np.clip(s0[j_][:,None]+np.arange(L)[None],0,nf-1)]; v_=np.where(np.isfinite(Pm[j_]),Pm[j_],0.); CS[j_,1:]=np.cumsum(v_*o_,1); CN[j_,1:]=np.cumsum(o_,1)
del Pm
def binned2(ps,b):
    a_=np.clip(b[None]*st-s0[ps][:,None],0,L); e_=np.clip(b[None]*st+st-s0[ps][:,None],0,L); r_=ps[:,None]; c=CN[r_,e_]-CN[r_,a_]; q=CS[r_,e_]-CS[r_,a_]; return np.where(c>0,q/np.maximum(c,1),np.nan)
def binned(p,b): return binned2(np.array([p]),b)[0]
nb=len(fc); hb=int(H/dt/st); bl=max(1,int(3/24/dt/st)); A=np.full((nb,6),np.nan); C=np.full((nb,4),np.nan); SK=np.full((nb,2),np.nan); radii=(1.,1.5,2.,2.5,3.,3.5); insb=np.array([ok[f-st//2:f-st//2+st].any() for f in fc])
for b0 in range(0,nb,bl):
    B=np.arange(b0,min(nb,b0+bl)); 
    if not insb[B].any(): continue
    m=B[len(B)//2]; b=np.arange(max(0,m-hb),min(nb,m+hb+1)); near=np.where(((col-X[m])**2+(row-Y[m])**2<22**2))[0]
    if len(near)<150: continue
    M=binned2(near,b); Mraw=M.copy(); ip={v:i for i,v in enumerate(b)}; D2=(col[near][:,None]-X[b][None])**2+(row[near][:,None]-Y[b][None])**2; M[D2<5.0**2]=np.nan; gb=np.isfinite(M).mean(0)>.3; gp=np.isfinite(M[:,gb]).sum(1)>.5*gb.sum(); 
    if gb.sum()<20: continue
    Mg=M[np.ix_(gp,gb)]; med=np.nanmedian(Mg,1,keepdims=True); nz=1.4826*np.nanmedian(abs(np.diff(Mg,axis=1)),1,keepdims=True)/2**.5+.3; W=(Mg-med)/nz; bad=~np.isfinite(W); W=np.where(bad,0,np.clip(W,-60,60))
    for _ in range(12): U,S,V=np.linalg.svd(W,full_matrices=False); R=(U[:,:K]*S[:K])@V[:K]; W[bad]=R[bad]
    tt=(b[gb]-m)/hb; Bs=np.column_stack([np.ones(gb.sum()),tt,V[:K].T*np.sqrt(gb.sum())]); pos={v:i for i,v in enumerate(b[gb])}; Mall=M[:,gb]
    for u in B:
        if not insb[u] or u not in pos: continue
        cx,cy=X[u],Y[u]; q=np.where((abs(col[near]-cx)<=5.5)&(abs(row[near]-cy)<=5.5))[0]
        if len(q)<100: continue
        dv=[];rr=[];xx=[];yy=[];bgv=[]
        for i in q:
            yv=Mall[i]; k=np.isfinite(yv); 
            if k.sum()<K+10: continue
            c=np.linalg.lstsq(Bs[k],yv[k],rcond=None)[0]; r=yv-Bs@c; sg=1.4826*np.nanmedian(abs(r[k])); k2=k&(abs(r)<4*sg+1e-6); c=np.linalg.lstsq(Bs[k2],yv[k2],rcond=None)[0]; pr=Bs[pos[u]]@c; dv.append(Mraw[i,ip[u]]-pr); bgv.append(pr); rr.append(np.hypot(col[near[i]]-cx,row[near[i]]-cy)); xx.append(col[near[i]]-cx); yy.append(row[near[i]]-cy)
        dv,rr,xx,yy,bgv=map(np.array,(dv,rr,xx,yy,bgv)); f=np.isfinite(dv); 
        if (rr[f]<=2.6).sum()<18: continue
        far=dv[f&(rr>=4.2)]; sk=np.median(far); SK[u]=sk,1.4826*np.median(abs(far-sk)); 
        for j,ra in enumerate(radii): w=np.clip(ra+.5-rr,0,1); A[u,j]=np.nansum(w*(dv-sk))
        w=(rr<=2.6)&f; a=(dv[w]-sk).sum(); C[u]=((dv[w]-sk)*xx[w]).sum()/a,((dv[w]-sk)*yy[w]).sum()/a,bgv[w].max(),0
lt=z['delta'][fc]*499.004784/86400; obs,sun=z['obs'][fc],z['sun'][fc]; d=np.linalg.norm(obs,axis=1); r=np.linalg.norm(sun,axis=1); al=np.degrees(np.arccos((obs*sun).sum(1)/d/r)); tj=np.array([z['jd'][f-st//2:f-st//2+st].mean() for f in fc])
o=dict(t=tj-lt,jd=tj,A=A,C=C,SK=SK,x=X,y=Y,V=z['V'][fc],red=5*np.log10(d*r),al=al,E=-obs/d[:,None],S=-sun/r[:,None],dt=dt*st,radii=radii); pickle.dump(o,open(f'F:/Lopside/referee3/lc2_{n}_{s}.pkl','wb'))
T=o['t']-2460000; k=np.isfinite(A[:,2]); print('good',k.sum(),'flux',np.nanmedian(A,0).round(1),'S/N',[round(np.nanmedian(A[:,j])/(np.nanmedian(abs(np.diff(A[k,j])))/.6745/2**.5),1) for j in range(6)])
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt; F=A[:,1]/np.nanmedian(A[:,1]); fig,ax=plt.subplots(2,1,figsize=(17,10)); ax[0].plot(T[k],F[k],'k.',ms=3); ax[0].set_ylim(-.2,2.2); ax[0].set_xticks(np.arange(np.floor(T[k][0]),T[k][-1]+1,.25)); ax[0].grid(alpha=.4); ax[0].tick_params(labelsize=6,rotation=90); p=(T*24/P0)%1; h=T<np.median(T[k])
for q,c in ((k&h,'b'),(k&~h,'r')): ax[1].plot(np.r_[p[q],p[q]+1],np.r_[F[q],F[q]],c+'.',ms=4)
ax[1].set_ylim(0,2); ax[1].grid(alpha=.4); ax[1].set_xticks(np.arange(0,2.01,.05)); ax[1].tick_params(labelsize=6); plt.tight_layout(); plt.savefig(f'F:/Lopside/referee3/r_{n}_{s}.png',dpi=50)
