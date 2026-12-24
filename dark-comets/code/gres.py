"""gres.py N ...: Gaia scan residuals transit by transit about the common Gaia+ground orbit (no push), and the out-of-plane value when each group of transits is left out in turn"""
import sys; TODO=[int(x) for x in sys.argv[1:]]; sys.argv=["x"]; import clean; from clean import *
def TM(zz,g_,tid): return zz.T if np.ndim(zz.T) and len(zz.T)==len(tid) else g_[:,1]
def go(n):
    q=find(n); c,i,e=IXg[n]; A=np.array(np.load(GF[c],mmap_mode='r')[i:e]); a,tt,O,b,nt=prep(A,CO); g_,tid=gaiarows(n); zz=Test(n,None,(g_,tid)); R=q['R']; sc=np.abs(R[:,:6]).max(0); d=np.zeros(7); d[:6]=np.linalg.lstsq(R[:,:6]/sc,R[:,9]+R[:,6]*q['A2'],rcond=None)[0]/sc; S=np.zeros_like(O); sun(tt,CC,INIT,LEN,DEG,S); st=list(range(6))
    for it in range(6):
        zz.D=q['D']; zz.t0,zz.x,zz.v,zz.A2=q['t0'],q['x']+d[:3],q['v']+d[3:6],0.; zz.rT=np.array([tt.min()-.1,tt.max()+.1]); zz.integrate(GMT,JM,tol=1e-11); zz.rT=np.zeros(0); zz.residuals(); tau=np.full(len(tt),.01)
        for _ in range(3): X,V,P=zz.at(tt-tau); tau=np.linalg.norm(X-O,axis=1)/173.1446326846693
        r=np.zeros((len(tt),2)); h=np.zeros((len(tt),2,9)); resid(X,P,O,S,a['ra'],a['de'],2*GMP[0]/C2,r,h); r-=b; g=(abs(r)<2500).all(1); o=nightly(a[g],tt[g],r[g],h[g],nt[g]); E=ground(o,np.zeros(9),lambda o:np.ones(len(o),bool)); M=E[0]; Hg=zz.h[:,:9]/zz.s[:,None]; z_=zz.o/zz.s; y=lst(np.r_[np.c_[Hg,z_],M],st); d[:6]+=y[:6]
    G=np.c_[Hg,z_]; T_=zz.T if len(zz.T)==len(z_) else None; print('==',n,'transit rows',len(z_),'error mas median %.2f'%np.median(zz.s)); assert zz.ng==len(z_); tm=np.bincount(zz.B,zz.T)/np.bincount(zz.B)-2451545; ix=np.arange(len(z_)); u=ix
    full=sol_([G,M],st+[8]); k=q['k']; print('  out of plane, all: %+.2e +- %.1e (%.1f)'%(full[0],full[1],full[0]/full[1])); 
    for j in range(len(u)):
        w=ix==j; x,s,c2=sol_([G[~w],M],st+[8]); (abs(z_[w])>3).any() and print('   t %8.1f  rows %2d  mean residual %+.2f mas, max %.2f, chi %.1f | without them %+.2e (%.1f)'%(tm[w].mean(),w.sum(),zz.o[w].mean(),abs(zz.o[w]).max(),np.sqrt((z_[w]**2).mean()),x,x/s))
for n in TODO: go(n)
