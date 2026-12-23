"""How many real fast spinners would the search catch? Real sampling and real noise (shuffled), with a wave planted. usage: plant.py part nparts total -> pl_<part>.pkl
Rows: number, H, points, seasons, planted f, planted peak-to-peak, passed stage 1, passed stage 2, right frequency (exact), right up to whole days"""
import sys,pickle,glob; sys.path.insert(0,'F:/AsteroidPairs/fast'); from confirm import *
p,q,N=int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3]); R=np.concatenate([np.load(f) for f in sorted(glob.glob(OUT+'real_*.npy'))]); rs=np.random.default_rng(77); L=np.sort(rs.choice(R['n'],N,replace=False))[p::q]; hh=dict(zip(R['n'].tolist(),R['H'].tolist())); o=[]; t0=time.time()
for i,n in enumerate(L):
    n=int(n); a,z=ground(n); r=np.random.default_rng(1000003*p+n); T,m,al,key=[np.array(x) for x in z[:4]]; g0=one(T,m,al,key)
    if g0 is None: continue
    # noise: magnitudes shuffled inside season and survey+band, on the raw series so that clipping and zero points are redone
    sea=np.cumsum(np.r_[0,np.diff(np.sort(T))>60]); s=np.empty(len(T),int); s[np.argsort(T)]=sea; k=s*10000+key; mm=m.copy()
    for u in np.unique(k): j=np.nonzero(k==u)[0]; mm[j]=mm[r.permutation(j)]
    noise=None
    for amp in (.15,.25,.35,.5):
        f=float(np.exp(r.uniform(np.log(FAST+.2),np.log(48)))) if r.random()<.7 else float(r.uniform(48,149)); y=mm.copy()
        for u in np.unique(s): j=s==u; y[j]+=amp/2*r.uniform(.5,1.)*np.cos(2*np.pi*(f*T[j]+r.random()))     # each year seen from another side: height 50 to 100 %
        g=one(T,y,al,key)
        if g is None: continue
        f0,df,S=run_scan(g,1.,FM,over=3.); fs,Ss,ff,Sf=peaks(f0,df,S); fs,Ss=fine(g,fs,df); ff,Sf=fine(g,ff,df)
        if noise is None:
            mx=[]
            for _ in range(3): gg=one(T,y,al,key,r); mx.append(float(run_scan(gg,1.,FM,over=3.)[2].max()) if gg is not None else 0.)
            noise=float(np.mean(mx)+1.54*max(np.std([R0 for R0 in mx]),1.5))      # expected highest of 10
        s1=Sf-Ss>=10 and Sf>=noise+14; s2=False
        if s1: v=survey_test(T,y,al,key,ff,max(.004,1.5/max(spanmax(g),20))); s2=sum(x['p']<=.001 for x in v.values())>=2
        d=ff-f; o.append((n,hh[n],len(g[0]),g[5],f,amp,s1,s2,abs(d)<.02,abs(d-round(d/1.00274)*1.00274)<.03 and abs(d)<4))
    if i%50==0: pickle.dump(o,open(F_+f'pl_{p}.pkl','wb')); print(p,i,len(L),'%.0f s'%(time.time()-t0),flush=True)
pickle.dump(o,open(F_+f'pl_{p}.pkl','wb')); print('DONE',p,len(o))
