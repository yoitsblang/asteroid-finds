"""TESS + ZTF (+ Gaia brightness) with the spin axis free as well, for one body, two touching, two apart. polefree.py N gaia(0/1) dist,dist
gaia=0: fitted without Gaia, then both foretell Gaia (only zero point and phase slope free)"""
import sys,glob,pickle,os,numpy as np,time; N=int(sys.argv[1]); USEG=int(sys.argv[2]); AS=sys.argv[3].split(','); sys.argv=['fair.py',str(N)]; exec(open('F:/Lopside/ztf/fair.py',encoding='utf8').read().split("if __name__=='__main__':\n    SH=")[0])
D=pickle.load(open(f'F:/Lopside/ztf/multi_{N}_touch.pkl','rb')); o=D['out']; q=.4*np.log(10); G=grid(400); ph0,S,O,ly,w,X,blk,tt=[np.array(D[k]) for k in('ph0','S','O','ly','w','X','blk','tt')]; LCS=D['LCS']; t0=time.time()
src=W_[N]['src']; SH={src:pickle.load(open(f'F:/Lopside/{src}.pkl','rb'))}; RAW=True; z=one(N,SH); sp=z['sp']; M_=L_.frame(sp['lam'],sp['bet']); RW=np.concatenate([(lambda a:a[a[:,0].astype(int)==N])(np.load(f)) for f in sorted(glob.glob('F:/Lopside/rows/*.npy'))]); _,ix=np.unique(np.round(RW[:,1],3),return_index=True); r=RW[ix]; r=r[np.isfinite(r[:,14])]
NOG=len(r)==0
if NOG: r=np.zeros((1,max(26,RW.shape[1] if RW.ndim>1 else 26))); r[0,1]=2457500; r[0,18]=r[0,21]=1; r[0,24]=r[0,25]=2; r[0,14]=15
T_,Dd=r[:,1],r[:,24]; T_=T_ if T_[0]>2e6 else T_+2455197.5; gph=np.radians(sp['phi0'])+2*np.pi*(T_-Dd*.0057755-sp['jd0'])/(sp['P']/24); gS,gO=r[:,18:21]@M_,r[:,21:24]@M_; gm=-q*(r[:,14]-5*np.log10(r[:,24]*r[:,25])); gal=np.arccos(np.clip((gS*gO).sum(1),-1,1)); gt=(T_-2457200)/(z['jd'].max()-2457200); gw=np.full(len(gm),1/(q*.03)); gX=np.c_[np.ones(len(gm)),gal]; nb0=blk.max()+1
if os.environ.get('DROPG'): # wild Gaia points: far off for one body, touching and apart alike (frozen fits of the run without Gaia)
    O0=pickle.load(open(f'F:/Lopside/ztf/pf_{N}_0_touch.pkl','rb')); Rm0=lambda t:np.array([[np.cos(t[1]),0,np.sin(t[1])],[np.sin(t[0])*np.sin(t[1]),np.cos(t[0]),-np.sin(t[0])*np.cos(t[1])],[-np.cos(t[0])*np.sin(t[1]),np.sin(t[0]),np.cos(t[0])*np.cos(t[1])]]); E=[]
    for K,(u,p,r_) in O0.items():
        R=Rm0(u[2:4]); s_,o_=gS@R,gO@R; ph=gph+2*np.pi*(u[0]+u[1]*gt); L=np.log(np.maximum(mat(s_,o_,ph,G)@r_[1],1e-12))
        if p is not None: k,a,el,sh=p; L=L+np.log(np.maximum(pts(ph-sh,s_,o_,k,a,el,30),1e-9)/np.maximum(pts(ph-sh,s_,o_,k,1e4,el,30),1e-9))
        y=(gm-L)/q; E.append(abs(y-np.median(y)))
    keep=np.min(E,axis=0)<float(os.environ['DROPG']); print('Gaia points dropped:',int((~keep).sum()),'of',len(keep),np.round(np.array(E)[:,~keep].T,2).tolist()); gph,gS,gO,gm,gal,gt,gw,gX=[v[keep] for v in (gph,gS,gO,gm,gal,gt,gw,gX)]
def add(A,B): return np.r_[A,B]
F=dict(ph0=add(ph0,gph),S=np.vstack([S,gS]),O=np.vstack([O,gO]),ly=add(ly,gm),w=add(w,gw),blk=add(blk,np.full(len(gm),nb0)),tt=add(tt,gt),X=np.block([[X,np.zeros((len(ly),2))],[np.zeros((len(gm),X.shape[1])),gX]])) if USEG else dict(ph0=ph0,S=S,O=O,ly=ly,w=w,blk=blk,tt=tt,X=X)
def Rm(t): a,b=t; ca,sa,cb,sb=np.cos(a),np.sin(a),np.cos(b),np.sin(b); return np.array([[cb,0,sb],[sa*sb,ca,-sa*cb],[-ca*sb,sa,ca*cb]])
T=lambda k,el:(1/(1+k**3))**(1/3)*el**(-2/3)*(1+k); bad=lambda p: not(.2<p[0]<=1 and .4<p[2]<=1 and p[1]<14) or p[1]<T(p[0],p[2])*.98
def C(u,p=None,NN=16,x0=None,it=5):
    if np.hypot(u[2],u[3])>.5: return (1e6,)
    R=Rm(u[2:4]); s_,o_=F['S']@R,F['O']@R; ph=F['ph0']+2*np.pi*(u[0]+u[1]*F['tt']); M=mat(s_,o_,ph,G); y=F['ly']
    if p is not None: k,a,el,sh=p; y=y-np.log(np.maximum(pts(ph-sh,s_,o_,k,a,el,NN),1e-9)/np.maximum(pts(ph-sh,s_,o_,k,1e4,el,NN),1e-9))
    return fit(M,G,y,F['w'],F['X'],it=it,x0=x0)
nm=lambda i:'ZTF' if i==len(LCS) else 'GAIA' if i>len(LCS) else LCS[i].split('_')[1]
def gaia(u,x,p):
    R=Rm(u[2:4]); s_,o_=gS@R,gO@R; ph=gph+2*np.pi*(u[0]+u[1]*gt); L=np.log(np.maximum(mat(s_,o_,ph,G)@x,1e-12)); lo=0*L
    if p is not None: k,a,el,sh=p; lo=np.log(np.maximum(pts(ph-sh,s_,o_,k,a,el,30),1e-9)/np.maximum(pts(ph-sh,s_,o_,k,1e4,el,30),1e-9))
    y=(gm-L-lo)/q; W=np.ones(len(y))
    for _ in range(25): c=np.linalg.lstsq(gX*W[:,None],y*W,rcond=None)[0]; e=y-gX@c; W=1/np.sqrt(1+(e/.1)**2)
    return e,-lo/q
def show(t,u,r,p=None):
    s=''; 
    if not USEG and not NOG: e,b=gaia(u,r[1],p); g=b>.03; y=b-e; s='| foretells Gaia to %.3f mag rms, half of points within %.3f'%(np.sqrt((e**2).mean()),np.median(abs(e)))+(' ; loss points %d strength %.2f+-%.2f'%(g.sum(),(y[g]*b[g]).sum()/(b[g]**2).sum(),e[~g].std()/np.sqrt((b[g]**2).sum())) if g.any() else '')
    print(N,'%-26s all %.0f of %d |'%(t,r[0],len(F['ly'])),' '.join('%s %.0f/%d'%(nm(i),(r[3][F['blk']==i]**2).sum(),(F['blk']==i).sum()) for i in np.unique(F['blk'])),'| axis moved %.1f deg'%np.degrees(np.hypot(u[2],u[3])),s,'%.0f s'%(time.time()-t0),flush=True)
def nm_(f,u0,st,n): 
    r=minimize(f,u0,method='Nelder-Mead',options=dict(maxfev=n,adaptive=True,initial_simplex=np.array([u0]+[u0+np.eye(len(u0))[j]*st[j] for j in range(len(u0))]))); return r.x,r.fun
x1=o['one'][1][1]; B=(1e9,)
for t in ((0,0),(.12,0),(-.12,0),(0,.12),(0,-.12)):
    u,c=nm_(lambda u:C(u,x0=x1+.02,it=5)[0],np.r_[o['one'][0][:2],t],(.01,.015,.05,.05),45); B=min(B,(c,*u))
u1,_=nm_(lambda u:C(u,x0=x1+.02,it=6)[0],np.array(B[1:]),(.004,.006,.02,.02),50); r1=C(u1,it=60,x0=x1+.02); show('ONE free rounded shape',u1,r1); OUT={'one':(u1,None,r1)}
for A in AS:
    be=(1e9,); old=o[A if A in o else min((k for k in o if k not in('one','touch')),key=lambda k:abs(float(k)-float(A) if A!='touch' else 0))]; p=old[1]; mk=lambda u:np.array([u[4],T(u[4],u[5])*1.001 if A=='touch' else float(A),u[5],u[6]]); f=lambda u:1e6 if bad(mk(u)) else C(u[:4],mk(u),x0=r1[1]+.02,it=4)[0]; x2=old[2][1]; f=lambda u:1e6 if bad(mk(u)) else C(u[:4],mk(u),x0=x2+.02,it=4)[0]
    for tl in (np.zeros(2),u1[2:4]):
        u0=np.r_[old[3][:2] if (tl==0).all() else u1[:2],tl,p[0],p[2],p[3]]; u,c=nm_(f,u0,(.006,.01,.05,.05,-.08,-.05,.04),110)
        if c<be[0]: be=(c,u)
    u,c=nm_(f,be[1],(.003,.005,.02,.02,-.04,-.03,.02),90); r2=C(u[:4],mk(u),28,x0=x2+.02,it=60); P_=mk(u); show('apart %.2f R'%P_[1] if A!='touch' else 'touching',u,r2,P_); print('       ratio %.2f long/short %.2f density %.2f'%(P_[0],1/P_[2],3*np.pi*P_[1]**3/(6.674e-11*(sp['P']*3600)**2)/1000)); OUT[A]=(u,P_,r2)
pickle.dump(OUT,open(f'F:/Lopside/ztf/pf_{N}_{USEG}_{AS[0]}.pkl','wb'))
