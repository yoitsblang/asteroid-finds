"""Second question of RULES.md: do ordinary asteroids carry a thin haze on average? Near minus far from the Sun, per group, matched in brightness, motion and sharpness; errors by resampling whole pictures."""
import pickle,numpy as np,sys
R=pickle.load(open('F:/AsteroidPairs/data/orb.pkl','rb')); Z=np.load('meas/wscore.npz'); T,r,z,se=Z['T'],Z['r'],Z['z'],Z['se']; V=pickle.load(open('meas/vet15.pkl','rb')); act=set(pickle.load(open('meas/active.pkl','rb')))
row=T[:,1].astype(int); inc,ec,a=[np.array([R[i][k] for i in row],float) for k in(6,7,8)]; q,Q=a*(1-ec),a*(1+ec); f=(T[:,11]-q)/(Q-q); star=np.array([any(m<4 and e<7 for e,m,n in V.get((int(t[0]),int(t[1])),[])) for t in T])
ok=(abs(z)<4)&~star&~np.isin(row,list(act)); tj=5.2/a+2*np.cos(np.radians(inc))*np.sqrt(a/5.2*(1-ec**2)); near,far=f<1/3,f>2/3
them=(a>3.05)&(a<3.25)&(inc<3.5)&(ec>.09)&(ec<.22); outer=(a>2.95)&(a<3.3)&~them; inner=(a>2.1)&(a<2.5)&(q>1.3); cell=np.floor(T[:,6]*2)*1e4+np.floor(T[:,4]/.2)*1e2+np.floor(T[:,5]/.2); _,cell=np.unique(cell,return_inverse=True); _,pic=np.unique(T[:,0],return_inverse=True); rng=np.random.default_rng(1)
def diff(A,B,y,W):
    n=cell.max()+1; wa,wb=[np.bincount(cell[g],W[g],n) for g in(A,B)]; sa,sb=[np.bincount(cell[g],(W*y)[g],n) for g in(A,B)]; u=(wa>0)&(wb>0); 
    if not u.any(): return np.nan
    h=wa[u]*wb[u]/(wa[u]+wb[u]); return (h*(sa[u]/wa[u]-sb[u]/wb[u])).sum()/h.sum()
def rep(nm,A,B,y=r):
    A,B=A&ok,B&ok; W=1/(se**2+.01**2); d=diff(A,B,y,W); b=[]
    for _ in range(300):
        k=np.bincount(rng.integers(0,pic.max()+1,pic.max()+1),minlength=pic.max()+1)[pic]; b.append(diff(A,B,y,W*k+1e-30))
    e=np.nanstd(b); print('%-34s %6d vs %6d  extra light %+.3f%% +- %.3f%%  (%.1f)'%(nm,A.sum(),B.sum(),d*92.1,e*92.1,d/e if e else 0)); return d,e
print('usable',ok.sum(),'asteroids',len(np.unique(row[ok])),'pictures',pic.max()+1)
if __name__=='__main__':
    rep('Themis-like near/far',them&near,them&far); rep('other outer belt near/far',outer&near,outer&far); rep('inner belt near/far',inner&near,inner&far); mb=(a>2.1)&(a<3.3)&(q>1.6); rep('near-Earth against belt',q<1.3,mb); rep('comet-like against belt',(tj<3)&(q<4.5),mb); rep('Themis near against inner belt',them&near,inner)
    y=T[:,10]-np.median(T[ok,10]); print('inner ring, for control:'); rep('Themis-like near/far 2-4',them&near,them&far,y); rep('inner belt near/far 2-4',inner&near,inner&far,y)
