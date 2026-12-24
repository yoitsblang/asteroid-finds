"""control: the same light curves with the periods of the OTHER asteroids; how often is the rank 1-2 of 400, and the strongest wave within the resolution?"""
from ecl import *
def powspec(t,e,w,fr):
    W=w.sum(); m=(w*e).sum()/W; y=e-m; c=np.cos(2*np.pi*np.outer(fr,t)); s=np.sin(2*np.pi*np.outer(fr,t)); wc=c@w/W; ws=s@w/W; YC=c@(w*y); YS=s@(w*y); CC=(c*c)@w-W*wc**2; SS=(s*s)@w-W*ws**2; CS=(c*s)@w-W*wc*ws; D=CC*SS-CS**2; return (YC**2*SS+YS**2*CC-2*YC*YS*CS)/D
rng=np.random.default_rng(5); lock={3626,16941,1965,5084,3457,1058,2316,7065,3930}; H={}
for f in sorted(glob.glob('lc/*.pkl')): H.setdefault(int(re.match(r'(\d+)_',os.path.basename(f)).group(1)),[]).append(f)
PS={n:d[n]['P'] for n in H if n not in lock}; tot=dict(own=[],other=[]); lines=[]
def rank(t,e,w,P,T):
    pp=np.exp(rng.uniform(np.log(.4),np.log(2.5),900))*P; pp=pp[abs(2/pp-2/P)>1.5/T][:400]; u=np.linspace(-.3/T,.3/T,5); z=powspec(t,e,w,2/P+u).max(); fr=(2/pp[:,None]+u).ravel(); R=powspec(t,e,w,fr).reshape(-1,5).max(1); return 1+(R>=z).sum()/len(R)*400,z,R.max()
for n,fs in H.items():
    if n in lock: continue
    h=None
    try: h=float(LC[n]['P'])
    except Exception: h=sp.get(n)
    for f in fs:
        L=pickle.load(open(f,'rb')); q=prep(L) if L is not None else None
        if q is None: continue
        t,y,w=q; T=t[-1]-t[0]
        if T<8: continue
        m=max(1,len(t)//1200); 
        def go(P):
            st=max(1.5,min(6,P))
            if st not in C:
                if h and h<16: c,fb,e,x=despin(t,y,w,24/h+np.linspace(-1.5/T,1.5/T,31),step=st)
                else: c,fb,e,x=despin(t,y,w,[1.],nh=0,step=st)
                s2=np.median((e*np.sqrt(w))**2)/.4549; w2=w/s2; g=abs(e)*np.sqrt(w2)<6; t2,e2,w2=t[g],e[g],w2[g]
                if m>1: b=np.arange(len(t2))//m; W=np.bincount(b,w2); t2,e2,w2=np.bincount(b,w2*t2)/W,np.bincount(b,w2*e2)/W,W
                C[st]=(t2,e2,w2)
            return rank(*C[st],P,T)
        C={}; a=go(PS[n]); tot['own'].append((n,os.path.basename(f)[:-4],a)); oth=[p for k,p in PS.items() if k!=n and 1.2/T<2/p and p<T*1.3]; oth=rng.permutation(oth)[:8]
        for p in oth: tot['other'].append((n,p,go(p)))
own=np.array([x[2][0] for x in tot['own']]); ot=np.array([x[2][0] for x in tot['other']]); print('own period: %d light curves, rank under 3 of 400: %d; other periods: %d tries, %d (%.1f %%)'%(len(own),(own<3).sum(),len(ot),(ot<3).sum(),100*(ot<3).mean())); f=(ot<3).mean(); from scipy.stats import binom; print('expected %.1f; chance of so many %.1e'%(f*len(own),binom.sf((own<3).sum()-1,len(own),f)))
for x in tot['own']:
    if x[2][0]<3: print('  ',x[1],'P %.4f'%PS[x[0]],'known' if d[x[0]]['known'] else '','chi2 %.0f, next %.0f'%(x[2][1],x[2][2]))
