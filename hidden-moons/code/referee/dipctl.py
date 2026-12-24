"""the same dip finder on every light curve; do the K deepest single dips fall on combs of a common period?"""
from dip1 import *
import glob,os,json,re,time
sys.path.insert(0,'F:/Moons'); cwd=os.getcwd(); os.chdir('F:/Moons'); from lc import LC; os.chdir(cwd)
import csv
sp={int(r[0]):abs(float(r[1])) for r in list(csv.reader(open('F:/Yark/dr4spin.csv')))[1:]}
W={}
for q in ('ps1','ps2'): W.update({x['n']:x['P'] for x in json.load(open('F:/Moons/%s_cv.json'%q))})
t0=time.time(); out={}
for p in sorted(glob.glob('F:/Moons/tess/lc/*.pkl')):
    f=os.path.basename(p)[:-4]; n=int(f.split('_')[0])
    if time.time()-t0>85: print('stop at',f); break
    try: t,y,N,B,L=raw(f)
    except Exception: continue
    if len(t)<250 or np.ptp(t)<8: continue
    h=None
    try: h=float(LC[n]['P'])
    except Exception: h=sp.get(n)
    dt=np.median(np.diff(t)); m=max(1,int(round(.0208/dt)))   # bin to 30 min or keep
    fr=24/h if h and h<16 else 0
    if m>1:
        k=np.arange(len(t))//m; c=np.bincount(k); t,y,N,B=(np.bincount(k,v)/c for v in (t,y,N,B)); dt*=m
    f1,e,s,x=clean(t,y,N,B,fr,5 if fr else 0,2.); ok=N<1.6*np.median(N); c,mm,nn=boxz(t[ok],e[ok],s,w=.12,step=.02,dt=dt); sc=1.4826*np.nanmedian(abs(mm-np.nanmedian(mm))); 
    if not np.isfinite(sc): continue
    def ext(sg,K=5):
        q=np.where(np.isfinite(mm),sg*mm,-9).copy(); o=[]
        for _ in range(K): i=q.argmax(); o.append((c[i],q[i]/sc,q[i])); q[abs(c-c[i])<.3]=-9
        return o
    out[f]=dict(n=n,P=W.get(n),dn=ext(-1),up=ext(1),cov=c[np.isfinite(mm)].tolist())
json.dump(out,open('dipctl.json','w')); print(len(out),'curves %.0f s'%(time.time()-t0))
print('curves by the fifth deepest dip in units of the scatter of the box means:'); L=sorted(out.items(),key=lambda x:-x[1]['dn'][4][1])
for f,v in L[:14]: print('  %-14s fifth dip %.1f (%.3f), fifth rise %.1f | dips'%(f,v['dn'][4][1],v['dn'][4][2],v['up'][4][1]),[(round(a,2),round(b,1)) for a,b,_ in v['dn']])
