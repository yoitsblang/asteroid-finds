"""look.py N ...: ground residuals along and across the path, year by year, about the orbit fitted (a) to Gaia alone, and closest passages to heavy asteroids"""
import sys; TD=[int(x) for x in sys.argv[1:]]; sys.argv=['x']; from clean import *; import lfit
from lmodel import *; HF=np.asarray(np.load('F:/Yark/pert_long.npy',mmap_mode='r'))
for n in TD:
    q=find(n); c,i,e=IXg[n]; A=np.array(np.load(GF[c],mmap_mode='r')[i:e]); a,tt,O,b,nt=prep(A,CO); R=q['R']; sc=np.abs(R[:,:6]).max(0); d=np.linalg.lstsq(R[:,:6]/sc,R[:,9]+R[:,6]*q['A2'],rcond=None)[0]/sc
    z=Test.__new__(Test); z.n=n; z.t0=q['t0']; z.x=q['x']+d[:3]; z.v=q['v']+d[3:6]; z.A2=0.; z.D=q['D']; z.T=np.array([min(tt.min(),z.t0-5),max(tt.max(),z.t0+5)]); z.rT=np.zeros(0); z.integrate(GMT,JM,tol=1e-10); tau=np.full(len(tt),.01)
    for _ in range(3): X,V,P=z.at(tt-tau); tau=np.linalg.norm(X-O,axis=1)/173.1446326846693
    S=np.zeros_like(O); sun(tt,CC,INIT,LEN,DEG,S); r=np.zeros((len(tt),2)); h=np.zeros((len(tt),2,9)); resid(X,P,O,S,a['ra'],a['de'],2*GMP[0]/C2,r,h); r-=b; dv=h[:,:,6]; dv=dv/np.linalg.norm(dv,axis=1)[:,None]; al=(r*dv).sum(1); ac=r[:,0]*dv[:,1]-r[:,1]*dv[:,0]; y=2000+(tt-2451545)/365.25
    print('==',n,'Gaia rows',len(R),'t0 %.1f'%(2000+(q['t0']-2451545)/365.25)); 
    for Y in np.unique(np.floor(y*2)/2): w=np.floor(y*2)/2==Y; print('  %.1f  %4d positions  along %+8.0f  across %+7.0f mas  spread %5.0f'%(Y,w.sum(),np.median(al[w]),np.median(ac[w]),1.48*np.median(abs(ac[w]-np.median(ac[w])))))
    ts=np.arange(2456600,2461390,1.); Xx,_,_=z.at(np.clip(ts,z.T[0],z.T[1])); L=[]
    for t,x in zip(ts,Xx): PX=np.zeros((HF.shape[2],3)); pertpos(t,HF,PX); L.append(np.linalg.norm(PX-x,axis=1))
    L=np.array(L); j=L.min(0); tj=L.argmin(0)
    for k in np.argsort(j)[:6]: print('     closest to heavy asteroid %d: %.4f AU in %.2f, GM %.4f km3/s2'%(PNUM[k],j[k],2000+(ts[tj[k]]-2451545)/365.25,PGM0[k]*(1 if PGM0.max()>1 else KM and 1)))
