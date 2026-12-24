from tess1 import *
import os,time
t0=time.time(); W={x['n']:x['P'] for q in('ps1','ps2') for x in json.load(open('F:/Moons/%s_cv.json'%q))}; tot=[];rng=np.random.default_rng(0)
for p_ in sorted(glob.glob('F:/Moons/tess/lc/*.pkl')):
    f=os.path.basename(p_)[:-4]; n=int(f.split('_')[0])
    if n not in W or time.time()-t0>95: continue
    try: z=get(f)
    except Exception as e: print(f,repr(e)); continue
    if z is None or len(z[0])<200 or np.ptp(z[0])<8: continue
    t,y,B,N=z; P=W[n]; T=np.ptp(t)
    # bin to 1.5 h for speed
    k=np.floor((t-t[0])/.0625).astype(int); u=np.unique(k); c=np.array([(k==i).sum() for i in u]); tb=np.array([t[k==i].mean() for i in u]); yb=np.array([np.median(y[k==i]) for i in u]); F=np.arange(.2,4,1/(6*T)); r=[]
    for kind in ('halves','lin/half','quad/half'):
        p,a=gls(tb,yb,trend(tb,kind),F); ed=np.arange(.2,4-1/T,1/T); ind=np.array([p[(F>=x)&(F<x+1/T)].max() for x in ed]); m=lambda PP:p[abs(F-2/PP)<.5/T].max() if 2/PP<4 and 2/PP>1.2/T else np.nan
        b=m(P); r.append((np.nan if np.isnan(b) else (1+(ind>b).sum())/len(ind))); i=p.argmax()
    # local rank: only frequencies within factor 2 (red noise)
    loc=(ed>1/P)&(ed<4/P); lr=(1+(ind[loc]>b).sum(),loc.sum()); tot.append((n,f,r,lr)); print('%-14s P/2 %.3f days %.0f rank share by trend %s | last trend: rank %d of %d within factor 2 of frequency; strongest %.3f d amp at P/2 %.4f'%(f,P/2,T,np.round(r,3),lr[0],lr[1],1/F[i],a[abs(F-2/P).argmin()]),flush=True)
q=np.array([x[2] for x in tot]); print('curves',len(tot),'asteroids',len({x[0] for x in tot}),'rank 1 with quad/half:',sum(x[3][0]==1 for x in tot),'expected by chance',round(sum(1/max(1,x[3][1]) for x in tot),1))
