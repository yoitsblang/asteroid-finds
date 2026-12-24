"""does the gap follow the angle during the month? gap2.py N model-file parts"""
import sys,os,numpy as np; N=int(sys.argv[1]); f=FILE_=sys.argv[2]; NP_=int(sys.argv[3]); src=open('F:/Lopside/ztf/seal.py',encoding='utf8').read(); i=src.index('def geom('); import datetime; j=src.index('t=np.arange(j0,j1,10'); sys.argv=['fair.py',str(N)]; exec(open('F:/Lopside/ztf/fair.py',encoding='utf8').read().split("if __name__=='__main__':\n    SH=")[0]); 
import re; mt=open('F:/Lopside/ztf/multi.py',encoding='utf8').read(); s_=W_[N]['src']; S_=pickle.load(open(f'F:/Lopside/{s_}.pkl','rb'))[0]; sp=spin(S_[(inv[N],W_[N]['model'])]); M_=L_.frame(sp['lam'],sp['bet']); u=N; exec(src[src.index('def geom('):src.index('t=np.arange(j0,j1,10')]); sys.argv=['two.py','none']; ns={}; exec(open('F:/Lopside/tess/two.py',encoding='utf8').read().split("if __name__")[0],ns); f=FILE_; d=ns['fold'](f); t,q,y,W=d['raw']; t=np.asarray(t); T=t+(2457000 if t[0]<1e6 else 0)
from scipy.optimize import minimize
m=np.nanpercentile(d['F'],95); ok=(W>.3)&(y/m>.2); l=np.log(np.maximum(y/m,.02)); dip=lambda x,c,w,r:.5*(np.tanh((x-c+w)/r)-np.tanh((x-c-w)/r)); B=np.array([np.nanmedian(l[ok&(q>=k/60)&(q<(k+1)/60)]) for k in range(60)]); a=int(np.nanargmin(B)); C0=(a+.5)/60
So,Oo,dd,rr,al,el=geom(T); dl=(np.degrees(np.arctan2(So[:,1],So[:,0])-np.arctan2(Oo[:,1],Oo[:,0]))+180)%360-180; print(f,'angle along the orbit from %.1f to %.1f deg over the month'%(dl[0],dl[-1]))
qe=np.quantile(T,np.linspace(0,1,NP_+1)); R=[]
for k in range(NP_):
    s0=ok&(T>=qe[k])&(T<=qe[k+1]); X=[];Y=[];I=[]
    for n_,c in enumerate((C0,(C0+.5)%1)): x=(q-c+.5)%1-.5; s=s0&(abs(x)<.17); X.append(x[s]);Y.append(l[s]);I.append(np.full(s.sum(),n_))
    X,Y,I=map(np.concatenate,(X,Y,I))
    def fit(p,out=False): # same gap and width in both drops, own centres and depths
        c1,c2,g,w,r=p
        if not(.006<w<.05 and .002<r<.03 and .02<g<.13 and max(abs(c1),abs(c2))<.09): return 1e9
        A=[]; 
        for n_,c in((0,c1),(1,c2)): z=(I==n_).astype(float); A+=[z,z*X,z*X**2,z*X**3,z*dip(X,c-g/2,w,r),z*dip(X,c+g/2,w,r)]
        A=np.array(A).T; co=np.linalg.lstsq(A,Y,rcond=None)[0]; return np.minimum((Y-A@co)**2,.06).sum()
    b=min((minimize(fit,(c_,c_,g_,w_,.008),method='Nelder-Mead',options=dict(maxiter=900)) for c_ in(-.02,0,.02) for g_ in(.045,.06,.075) for w_ in(.012,.022)),key=lambda r:r.fun); s2=b.fun/(len(X)-17); g=b.x[2]; P=[(z,minimize(lambda p:fit((p[0],p[1],g+z,p[2],p[3])),np.delete(b.x,2),method='Nelder-Mead',options=dict(maxiter=400)).fun) for z in(-.012,-.006,.006,.012)]; er=np.mean([abs(z)/np.sqrt(max((v-b.fun)/s2,1e-6)) for z,v in P]); R.append((np.mean(dl[s0]),360*g,360*er)); print('   part %d: Sun-observer angle %.1f deg, gap measured %.1f +- %.1f deg, half width of a dip %.1f deg, points %d'%(k+1,R[-1][0],360*g,360*er,360*b.x[3],len(X)))
R=np.array(R); w=1/R[:,2]**2; print('   measured minus angle: mean %.2f +- %.2f deg'%(((R[:,1]-R[:,0])*w).sum()/w.sum(),1/np.sqrt(w.sum()))); np.save(f'F:/Lopside/ztf/gap_{f}.npy',R)
