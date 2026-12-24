"""THIRD TELESCOPE. The fits of multi.py (TESS + ZTF) are frozen; each foretells the brightness Gaia measured (2014 to 2020, never used). Free: one zero point and one slope with phase angle. gaiab.py N .."""
import sys,glob,pickle,os,numpy as np; NN=[int(x) for x in sys.argv[1:]]; sys.argv=['fair.py',*map(str,NN)]; exec(open('F:/Lopside/ztf/fair.py',encoding='utf8').read().split("if __name__=='__main__':\n    SH=")[0])
RW=np.concatenate([np.load(f) for f in sorted(glob.glob('F:/Lopside/rows/*.npy'))]); q=.4*np.log(10)
for N in NN:
    D=pickle.load(open(f'F:/Lopside/ztf/multi_{N}_touch.pkl','rb')); o=D['out']; src=W_[N]['src']; S_=pickle.load(open(f'F:/Lopside/{src}.pkl','rb'))[0]; sp=spin(S_[(inv[N],W_[N]['model'])]); M_=L_.frame(sp['lam'],sp['bet']); r=RW[RW[:,0].astype(int)==N]; _,ix=np.unique(np.round(r[:,1],3),return_index=True); r=r[ix]; r=r[np.isfinite(r[:,14])]
    T,Dd=r[:,1],r[:,24]; T=T if T[0]>2e6 else T+2455197.5; ang=np.radians(sp['phi0'])+2*np.pi*(T-Dd*.0057755-sp['jd0'])/(sp['P']/24); S,O=r[:,18:21]@M_,r[:,21:24]@M_; m=r[:,14]-5*np.log10(r[:,24]*r[:,25]); al=np.degrees(np.arccos(np.clip((S*O).sum(1),-1,1))); jm=2457200; A=np.c_[np.ones(len(T)),al]; jz=D['tt']; 
    # tt scale of multi: (t-2457200)/(last ZTF day-2457200)
    SH={src:pickle.load(open(f'F:/Lopside/{src}.pkl','rb'))}; RAW=True; z=one(N,SH); tt=(T-2457200)/(z['jd'].max()-2457200); G=grid(400)
    def fore(be,p): v=be[1][:2] if False else None
    def pred(v,x,p=None):
        ph=ang+2*np.pi*(v[0]+v[1]*tt); L=np.log(np.maximum(mat(S,O,ph,G)@x,1e-12))
        if p is not None: k,a,el,sh=p; lo=np.log(np.maximum(pts(ph-sh,S,O,k,a,el,36),1e-9)/np.maximum(pts(ph-sh,S,O,k,1e4,el,36),1e-9)); return -L/q,-lo/q
        return -L/q,0*L
    def chi(y,s=.03):
        c=np.zeros(2); w=np.ones(len(y))
        for _ in range(20): c=np.linalg.lstsq(A*w[:,None],y*w,rcond=None)[0]; e=y-A@c; w=1/np.sqrt(1+(e/.1)**2)
        return e
    res={}
    for K in o:
        be=o[K]; 
        if K=='one': v,x,p=be[0][:2],be[1][1],None
        else: v,x,p=be[3][:2],be[2][1],be[1]
        a,b=pred(v,x,p); e=chi(m-a-b); res[K]=(1.4826*np.median(abs(e-np.median(e))),np.sqrt((e**2).mean()),e,b)
    print(N,'Gaia points',len(T),'%.0f to %.0f'%(T.min(),T.max()),'| error of the forecast in mag, all points (rms):',' '.join('%s %.3f'%(K,res[K][1]) for K in res))
    kb=min((k for k in o if k not in('one','touch')),key=lambda k:o[k][0]); be=o[kb]; a,b=pred(be[3][:2],be[2][1],be[1]); g=b>.03; y=chi(m-a-b)+b
    if g.any():
        off=np.std((y-b)[~g]); s=(y[g]*b[g]).sum()/(b[g]**2).sum(); W=[]
        for sft in np.radians(np.arange(25,156,5)): v=be[3][:2]; k,aa,el,sh=be[1]; a2,b2=pred(v,be[2][1],(k,aa,el,sh+sft)); gg=b2>.03; yy=chi(m-a2-b2)+b2; W.append((yy[gg]*b2[gg]).sum()/max((b2[gg]**2).sum(),1e-9) if gg.sum()>2 else np.nan)
        print('   pair at',kb,': loss foretold on',int(g.sum()),'points | measured over foretold %.2f +- %.2f'%(s,off/np.sqrt((b[g]**2).sum())),'| wrong turns %.2f to %.2f'%(np.nanmin(W),np.nanmax(W)),'| scatter where no loss %.3f'%off); print('   foretold/measured:',' '.join('%.2f/%.2f'%(p_,q_) for p_,q_ in sorted(zip(b[g],y[g]),reverse=True)[:14]))
    else: print('   no loss foretold for any Gaia point')
