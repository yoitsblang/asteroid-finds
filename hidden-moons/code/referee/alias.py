"""does the best period equal half the spin, or an alias of the spin through Gaia's own 6 h turn?"""
import json,csv,sys,numpy as np; sys.path.insert(0,'F:/Moons'); import os; os.chdir('F:/Moons')
from lc import LC
sp={int(r[0]):abs(float(r[1])) for r in list(csv.reader(open('F:/Yark/dr4spin.csv')))[1:]}; d={}
for f in ['ps1_0.json','ps2_0.json','ps2_1.json']: d.update(json.load(open(f)))
sec=set(json.load(open('referee/sec.json'))); K=[int(k) for k in d if d[k]['L']]; f0=np.array([1/d[str(k)]['L'][0][1] for k in K]); isec=np.array([k in sec for k in K]); T=1900.; fg=24/6.00394
def db(k):
    try: return float(LC[k]['P'])
    except Exception: return np.nan
S={'DR4':np.array([24/sp[k] if k in sp else np.nan for k in K]),'database':np.array([24/db(k) for k in K])}; rng=np.random.default_rng(0)
def cnt(fs,m,n,tol,w):
    g=abs(m*fs-n*fg); return (abs(g-f0)<tol)&w
for w,wn in ((np.ones(len(K),bool),'all'),(isec,'secure')):
  for src,tol in (('DR4',1.2/T),('database',.003)):
    fs=S[src]; print(wn,src,'spins known',np.isfinite(fs[w]).sum())
    for m,nn in ((1,(0,)),(2,(0,)),(3,(0,)),(4,(0,)),(.5,(0,)),(1,(1,2,3)),(2,(1,2,3,4,5,6))):
        a=np.zeros(len(K),bool); 
        for n in nn: a|=cnt(fs,m,n,tol,w)
        q=[]
        for _ in range(100):
            p=rng.permutation(fs); b=np.zeros(len(K),bool)
            for n in nn: b|=cnt(p,m,n,tol,w)
            q.append(b.sum())
        print('   orbit frequency = %g x spin%s: %d, swapped %.1f (max %d) %s'%(m,'' if nn==(0,) else ' minus n x Gaia turn n=%s'%(nn,),a.sum(),np.mean(q),max(q),[K[i] for i in np.nonzero(a)[0]][:12]))
