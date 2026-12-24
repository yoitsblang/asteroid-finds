"""half-orbit wave: one number per asteroid, periods permuted between asteroids"""
from dip1 import *
import glob,os,json,csv,time
sys.path.insert(0,'F:/Moons'); cwd=os.getcwd(); os.chdir('F:/Moons'); from lc import LC; os.chdir(cwd)
sp={int(r[0]):abs(float(r[1])) for r in list(csv.reader(open('F:/Yark/dr4spin.csv')))[1:]}; W={}
for q in ('ps1','ps2'): W.update({x['n']:x for x in json.load(open('F:/Moons/%s_cv.json'%q))})
lock={3626,16941,1965,5084,3457,1058,2316,7065,3930,26382,3139,2531,3420,873,761,1313,4585,1805,5780,3581,7138,6734}; t0=time.time(); G={}
def gls(t,y,A,F):
    Q,_=np.linalg.qr(A); r=y-Q@(Q.T@y); w=2*np.pi*np.outer(F,t); c,s=np.cos(w),np.sin(w); c-=(c@Q)@Q.T; s-=(s@Q)@Q.T; a=(c*c).sum(1);b=(s*s).sum(1);d=(c*s).sum(1);x=c@r;z=s@r; D=a*b-d*d; return np.where(D>1e-6*a*b,(x*x*b+z*z*a-2*x*z*d)/D,0)/(r@r)
for p in sorted(glob.glob('F:/Moons/tess/lc/*.pkl')):
    f=os.path.basename(p)[:-4]; n=int(f.split('_')[0])
    if n not in W: continue
    try: t,y,N,B,L=raw(f)
    except Exception: continue
    if len(t)<250 or np.ptp(t)<8: continue
    h=None
    try: h=float(LC[n]['P'])
    except Exception: h=sp.get(n)
    f1,e,s,x=clean(t,y,N,B,24/h if h and h<16 else 0,5,4.); ok=(N<2*np.median(N))&(abs(e)<6*s); t,e=t[ok],e[ok]; k=np.floor((t-t[0])/.0625).astype(int); u,ix=np.unique(k,return_inverse=True); c=np.bincount(ix); tb=np.bincount(ix,t)/c; eb=np.bincount(ix,e)/c; g=c>=.4*np.median(c); tb,eb=tb[g],eb[g]; T=np.ptp(tb); xx=(tb-tb.mean())/T; F=np.arange(1.2/T,6.,1/(8*T)); pw=gls(tb,eb,np.c_[np.ones(len(tb)),xx,xx*xx],F); G.setdefault(n,[]).append((f,T,F,pw))
def score(g,P):
    """share of independent frequencies within a factor 2 that are at least as strong"""
    f,T,F,pw=g; f0=2/P
    if f0<1.6/T or f0>5.5: return np.nan
    a=pw[abs(F-f0)<=.35/T].max(); e=np.arange(max(F[0],f0/2),min(F[-1],f0*2),.7/T); e=e[abs(e-f0)>1/T]; r=np.array([pw[abs(F-x)<=.35/T].max() for x in e]); return (1+(r>=a).sum())/(1+len(r))
def ast(n,P,skip=()):
    u=[score(g,P) for g in G[n] if g[0] not in skip]; u=[x for x in u if x==x]; return (np.mean(-np.log(u)),min(u),len(u)) if u else (np.nan,np.nan,0)
rng=np.random.default_rng(3)
def test(K,nm,skip=()):
    K=[n for n in K if len([g for g in G[n] if g[0] not in skip])]; P=np.array([W[n]['P'] for n in K]); M=np.array([[ast(n,p,skip)[0] for p in P] for n in K]); H=np.array([[any(score(g,p)<=.05 for g in G[n] if g[0] not in skip) for p in P] for n in K]); m=len(K); ok=np.isfinite(np.diag(M)); use=np.nonzero(ok)[0]; own=M[use,use].sum(); ho=H[use,use].sum(); s=[];hh=[]
    for _ in range(20000):
        q=rng.permutation(len(use)); v=M[use,use[q]]; bad=~np.isfinite(v); s.append(np.where(bad,np.nanmean(M[use],1),v).sum()); hh.append(H[use,use[q]].sum())
    s=np.array(s); hh=np.array(hh); print('%s: %d asteroids, %d curves; summed score %.1f, permuted %.1f +- %.1f, greatest %.1f, p = %.1e (z %.1f) | asteroids with a curve in the top 5 %%: %d, permuted %.1f +- %.1f, p = %.1e'%(nm,len(use),sum(len(G[K[i]]) for i in use),own,s.mean(),s.std(),s.max(),(1+(s>=own).sum())/20001,(own-s.mean())/s.std(),ho,hh.mean(),hh.std(),(1+(hh>=ho).sum())/20001)); return K,M,use
sec=json.load(open('sec.json')); A=[n for n in G if n not in lock]; print('loaded %.0f s'%(time.time()-t0),len(G),'asteroids',sum(map(len,G.values())),'curves; locked left out',[n for n in G if n in lock])
K,M,use=test(A,'all'); test([n for n in A if n!=6905],'without 6905'); test([n for n in A if n not in(6905,) and not W[n]['known']],'without 6905 and known doubles'); test([n for n in A if n not in(6905,3514,6364,901)],'without 6905 3514 6364 901'); test([n for n in A if W[n]['P']<10],'orbits under 10 d'); test([n for n in A if n in sec and W[n]['left']<1.5 and W[n]['rel']<1.2 and W[n]['P']<10],'class A')
z=[]
for i in use: n=K[i]; row=M[i][np.isfinite(M[i])]; z.append(((M[i,i]-row.mean())/row.std(),n,len(G[n]),W[n]['P'],M[i,i],(row>=M[i,i]).mean(),[round(score(g,W[n]['P']),3) for g in G[n]]))
print('per asteroid: number, orbit, share of the other periods that do as well, rank share per curve'); [print('  %6d %7.3f d  %.2f  %s'%(q[1],q[3],q[5],q[6])) for q in sorted(z,key=lambda q:q[5])[:16]]; print('%.0f s'%(time.time()-t0))
