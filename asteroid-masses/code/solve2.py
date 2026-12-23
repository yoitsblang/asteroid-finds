"""All small asteroids together: masses of the big ones and of the ghosts. solve.py [gaia|both] [open]. Without 'open' only ghosts and precision are printed."""
import sys,glob,pickle,json,numpy as np
from collections import defaultdict
PT=json.load(open('pert.json')); PN=np.array([int(p) for p in PT]); G0=np.array([PT[str(p)]['fin'] or PT[str(p)]['gm'] for p in PN]); GI=np.load('ghost_ix.npy'); NP=len(PN); N=NP+len(GI); GN=np.r_[G0,G0[GI]]
def load():
    Q={}; [Q.update(pickle.load(open(f,'rb'))) for f in sorted(glob.glob('ne2/*.pkl'))]; return Q
def reduce(r,use,mass=None,sysadd=0.):
    """state and drift eliminated; robust: measurements over 5 errors dropped, errors scaled up if chi square per number is over 1. mass: current corrections"""
    h,o,s=r['h'],r['o'],r['s']; k=np.zeros(len(o),int)
    if use in('both','all') and 'ro' in r: h=np.r_[h,r['rh']]; o=np.r_[o,r['ro']]; s=np.r_[s,np.sqrt(r['rs']**2+sysadd)]; k=np.r_[k,np.ones(len(r['ro']),int)]
    if use in('ground','all') and 'gh' in r: h=np.r_[h,r['gh']]; o=np.r_[o,r['go']]; s=np.r_[s,np.ones(len(r['go']))]; k=np.r_[k,np.full(len(r['go']),2)]
    jm=r['jm']; nm=len(jm); pr=np.zeros(7+nm); pr[6]=1/r['sA']; pr[7:]=1/(GN[jm]+.002); y=o.copy()
    if mass is not None: y=y-h[:,7:]@mass[jm]; A=h[:,:7]; pr=pr[:7]
    else: A=h
    g=np.ones(len(o),bool); f=np.ones(len(o))
    for it in range(4):
        W=1/(s*f); M=np.r_[A[g]*W[g][:,None],np.diag(pr)]; b=np.r_[y[g]*W[g],np.zeros(len(pr))]; sc=np.sqrt((M**2).sum(0))+1e-300; x=np.linalg.lstsq(M/sc,b,rcond=1e-14)[0]/sc; e=(y-A@x)/s
        for c in (0,1):
            w=k==c
            if (w&g).sum()>8: q=(e[w&g]**2).mean()*(w&g).sum()/max((w&g).sum()-(6 if c==0 else 1),1); f[w]=max(1.,np.sqrt(q))
        g=(abs(e)<5*f)|(k==2)
    W=np.where(g,1/(s*f),0); H=h*W[:,None]; S=H[:,:7]; B=H[:,7:]; q=y0=o*W; sc=np.sqrt((S**2).sum(0)); S=S/sc; P=np.diag((pr[:7]/sc)**2); I=np.linalg.pinv(S.T@S+P,rcond=1e-15,hermitian=True); SB=S.T@B; Sq=S.T@q; return jm,B.T@B-SB.T@I@SB,B.T@q-SB.T@I@Sq,(e[k==0][g[k==0]]**2).mean(),(e[k==1][g[k==1]]**2).mean() if (k==1).any() else np.nan,f[0],f[-1],(~g).sum()
def glob_(Q,use,sel=None,prior=1.,iters=3,sysadd=0.):
    m=None
    for it in range(iters):
        M=np.zeros((N,N)); b=np.zeros(N); R={}
        for n,r in Q.items():
            if sel is not None and not sel(n): continue
            if len(r['o'])<10: continue
            jm,A,c,*st=reduce(r,use,m,sysadd); 
            if st[0]>9: continue
            M[np.ix_(jm,jm)]+=A; b[jm]+=c; R[n]=(jm,A,c,*st)
        P=np.diag(1/(prior*(GN+.002))**2); C=np.linalg.inv(M+P); m=C@b
    return m,np.sqrt(np.diag(C)),M,b,R,C
if __name__=='__main__':
    use=sys.argv[1]; Q=load(); m,s,M,b,R,C=glob_(Q,use); pr=GN+.002; inf=1-(s/pr)**2; w=(np.arange(N)>=NP)&(inf>.2); z=m/np.sqrt(np.maximum(s**2-0,1e-30))
    # pull of a ghost: the estimate without the prior, over its error
    sf=1/np.sqrt(np.maximum(1/s**2-1/pr**2,1e-30)); mf=m*sf**2/s**2; z=mf/sf; print(use,len(R),'small asteroids; chi2 Gaia median %.2f, Rubin median %.2f'%(np.median([r[3] for r in R.values()]),np.nanmedian([r[4] for r in R.values()])),'dropped numbers',sum(r[7] for r in R.values()))
    print('ghosts measured',w.sum(),'pull: mean %.2f, scatter %.2f, 68%% half-width %.2f, largest'%(z[w].mean(),z[w].std(),np.percentile(abs(z[w]),68)),np.round(np.sort(abs(z[w]))[-5:],1))
    a=np.arange(N)<NP; print('real ones: expected over 3 / 5 / 10 errors',[(GN[a]/sf[a]>k).sum() for k in(3,5,10)],'ghosts would be',[(GN[~a]/sf[~a]>k).sum() for k in(3,5,10)])
    np.savez(f'sol2_{use}.npz',m=mf,s=sf,pn=PN,g0=G0)
