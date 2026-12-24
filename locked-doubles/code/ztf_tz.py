"""the reverse forecast: pair fitted to ZTF alone, then TESS months point by point. tz.py N dist file .."""
import sys,os; N=int(sys.argv[1]); A=sys.argv[2]; F_=sys.argv[3:]; sys.argv=['multi.py',str(N),A]; exec(open('F:/Lopside/ztf/multi.py',encoding='utf8').read().split("pickle.dump(dict(out=out")[0])
be=out[A]; p,v=be[1],be[3][:2]; k,a,el,sh=p
for f in F_:
    d=ns['fold'](f,50); t,q_,y,W=d['raw']; T0=np.median(t); T0+=2457000 if T0<1e6 else 0
    ph=2*np.pi*q_+2*np.pi*(v[0]+v[1]*TTf(T0)); n=len(ph); S1,O1=np.tile(d['Se'],(n,1)),np.tile(d['Oe'],(n,1)); lf=lambda tu:pts(ph+tu-sh,S1,O1,k,a,el,24)/pts(ph+tu-sh,S1,O1,k,1e4,el,24); m=mat(S1,O1,ph,G)@be[2][1]; m=m/np.median(m)
    ok=np.isfinite(y)&(W>.0); sg=d['sg']
    def st(tu):
        L=lf(tu); X_=np.c_[m,m*(1-L)][ok]; Y=y[ok]; w_=np.ones(len(Y))
        for _ in range(8): c=np.linalg.lstsq(X_*w_[:,None],Y*w_,rcond=None)[0]; r=Y-X_@c; s=1.4826*np.median(abs(r)); w_=1/np.sqrt(1+(r/3/s)**2)
        C_=np.linalg.inv((X_*w_[:,None]).T@(X_*w_[:,None]))*s*s; return -c[1]/c[0],np.sqrt(C_[1,1])/c[0],L,r,s
    s,es,L,r,sc=st(0.); g=(1-L[ok])>.05; print(f,'points',ok.sum(),'in a foretold drop',g.sum(),'scatter per point %.2f'%sc,'| STRENGTH %.2f +- %.2f (1 = as foretold)'%(s,es)); B=[st(x)[0]/st(x)[1] for x in np.radians(np.arange(20,161,10))]; print('   turned by 20 to 160 deg: errors from %.1f to %.1f (real %.1f)'%(min(B),max(B),s/es))
    tt_=t[ok]; e=np.cumsum(np.r_[0,(np.diff(np.where(g)[0])>3).astype(int)]) if g.any() else []; ii=np.where(g)[0]
    for j in np.unique(e): h=ii[e==j]; h=h[(1-L[ok][h])>.15]; print('   drop at %.2f'%np.median(tt_[ii[e==j]]),'points',len(h),'foretold light %.2f measured %.2f +- %.2f'%(L[ok][h].mean(),(y[ok]/m[ok])[h].mean()/np.median((y[ok]/m[ok])[~g]),sc/np.sqrt(max(len(h),1)))) if len(h) else None
