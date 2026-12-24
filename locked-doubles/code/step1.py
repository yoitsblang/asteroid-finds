"""STEP 1: is the light centre swinging with the spin as the shape says? One common k. Controls: 23 turned phases, W of another asteroid."""
import sys,pickle,glob,numpy as np
AUK=149597870.7; P={}
for f in glob.glob('F:/Lopside/mod/*.pkl'): P.update(pickle.load(open(f,'rb')))
def phot(d,m):
    """Gaia brightness against the model at 24 turned phases: chi2-like scatter; returns scatter ratio list"""
    r=d['r']; g=r[:,14]-5*np.log10(r[:,24]*r[:,25]); al=r[:,5]; ok=np.isfinite(g); B=np.c_[np.ones(ok.sum()),al[ok]]; out=[]
    if ok.sum()<20: return None
    for j in range(24):
        y=g[ok]+2.5*np.log10(np.maximum(m['I'][j][ok],1e-6)); w=np.ones(len(y))
        for _ in range(8): x=np.linalg.lstsq(B*w[:,None],y*w,rcond=None)[0]; e=y-B@x; s=1.4826*np.median(abs(e))+1e-6; w=1/np.sqrt(1+(e/2.5/s)**2)
        out.append(np.sqrt((w*w*e*e).sum()/(w*w).sum()))
    return np.array(out)
def fitk(d,m,turns=range(24),W=None):
    """returns for each turn (a,b): sum p*y/s2, sum p*p/s2 for the swing part after the orbit, ball part and constant were fitted freely"""
    r=d['r']; R=d['D']/2; mk=r[:,4]; y=r[:,7].copy(); s=np.sqrt(r[:,2]+r[:,3]+.2**2+(.015*d['D']*mk)**2); mean=m['al'].mean(0); C=np.c_[r[:,8:14],mean*R*mk,np.ones(len(y))]; C=C/np.sqrt((C**2).sum(0)); w=1/s
    for _ in range(6): Q=np.linalg.qr(C*w[:,None])[0]; e=y*w-Q@(Q.T@(y*w)); q=1.4826*np.median(abs(e)); w=1/s/np.sqrt(1+(e/3/max(q,.3))**2)
    f=max(.5,np.sqrt((e**2).sum()/max(5,len(y)-8))); e=e/f; out=[]
    for j in turns:
        p=((m['al'][j] if W is None else W[j])-mean)*R*mk*w/f; p=p-Q@(Q.T@p); out.append(((p*e).sum(),(p*p).sum()))
    return np.array(out),f
if __name__=='__main__':
    L=[]
    for u,d in P.items():
        if d['D']<12 or len(d['r'])<30: continue
        for m in d['m']:
            ph=phot(d,m)
            if ph is None: continue
            ab,f=fitk(d,m); L.append((u,m['model'],d['D'],len(d['r']),ph,ab,f,m['spin']['P']))
    pickle.dump(L,open('F:/Lopside/step1.pkl','wb')); N=len({l[0] for l in L}); print('asteroids',N,'models',len(L))
    best=np.array([l[4][0]==l[4].min() for l in L]); gain=np.array([np.median(l[4])/l[4][0] for l in L]); print('brightness: true phase is the best of 24 in %d of %d; median scatter true %.3f, median of turned %.3f mag'%(best.sum(),len(L),np.median([l[4][0] for l in L]),np.median([np.median(l[4]) for l in L])))
    def tell(nm,K):
        A=sum(l[5] for l in K); k=A[:,0]/A[:,1]; e=1/np.sqrt(A[:,1]); print('%-46s n %5d  k %.3f +- %.3f (%.0f errors); turned: highest %.3f lowest %.3f'%(nm,len(K),k[0],e[0],k[0]/e[0],k[1:].max(),k[1:].min())); return k
    k=tell('all models',L); print(np.round(k,3)); near=[l for l in L if np.argmin(l[4]) in(0,1,23)]; tell('brightness phase fits (best within 15 deg)',near); tell('brightness clear (scatter 1.3x smaller)',[l for l in near if np.median(l[4])/l[4][0]>1.3])
    for a,b in((12,20),(20,35),(35,60),(60,100),(100,2000)): tell('  same, %d-%d km'%(a,b),[l for l in near if np.median(l[4])/l[4][0]>1.3 and a<=l[2]<b])
