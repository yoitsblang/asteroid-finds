"""referee: own TESS photometry. Cube is used only to know where pixels are; everything after the raw pixels is mine.
usage ext.py N sector cam ccd [frame_from frame_to]"""
import sys,os,time,json,urllib.parse,urllib.request,numpy as np
sys.path.insert(0,'F:/AsteroidPairs/tess'); from tessast import Cube
from concurrent.futures import ThreadPoolExecutor
n,s,cam,ccd=map(int,sys.argv[1:5]); HW=int(os.environ.get('HW','5')); TL=float(os.environ.get('TL','55')); T0=time.time(); D='F:/Lopside/referee/tess/'; tag=f'{n}_{s}_{cam}_{ccd}'
c=Cube(s,cam,ccd); t=(c.t0+c.t1)/2; good=np.isfinite(t)&(t>0); idx=np.arange(len(t)); bt=np.interp(idx,idx[good],t[good]); bc=np.where(np.isfinite(c.bc),c.bc,0.); tdb=bt+2457000-bc      # spacecraft TDB
eph=D+f'eph_{tag}.npy'
if not os.path.exists(eph):
    q={'format':'json','COMMAND':f"'{n};'",'CENTER':"'500@-95'",'START_TIME':f"'JD{tdb.min()-.1:.4f}'",'STOP_TIME':f"'JD{tdb.max()+.1:.4f}'",'STEP_SIZE':"'1h'",'QUANTITIES':"'1,9,20,43'",'ANG_FORMAT':'DEG','CSV_FORMAT':'YES','CAL_FORMAT':'JD','EXTRA_PREC':'YES','TIME_TYPE':'TT'}
    R=json.loads(urllib.request.urlopen('https://ssd.jpl.nasa.gov/api/horizons.api?'+urllib.parse.urlencode(q),timeout=60).read())['result']; L=R[R.index('$$SOE')+5:R.index('$$EOE')].strip().split('\n'); L=[[z.strip() for z in l.split(',')] for l in L]; np.save(eph,np.array([[float(l[0]),float(l[3]),float(l[4]),float(l[5]) if l[5] not in('','n.a.') else np.nan,float(l[7]),float(l[9])] for l in L]))
E=np.load(eph); I=lambda k:np.interp(tdb,E[:,0],E[:,k]); x,y=c.px(I(1),I(2)); inside=(x>45+HW)&(x<c.nc-48-HW)&(y>HW+2)&(y<c.nr-36-HW); f=np.where(inside)[0]; f0,f1=f[0],f[-1]
if len(sys.argv)>5: f0,f1=max(f0,int(sys.argv[5])),min(f1,int(sys.argv[6]))
X,Y=np.floor(x[f0:f1+1]+.5).astype(int),np.floor(y[f0:f1+1]+.5).astype(int); need={}
for a,b in set(zip(X.tolist(),Y.tolist())):
    for r in range(b-HW,b+HW+1): need.setdefault(r,set()).update(range(a-HW,a+HW+1))
runs=[]
for r in sorted(need):
    v=sorted(need[r]); st=v[0]; pr=st
    for w in v[1:]+[None]:
        if w is None or w!=pr+1 or w-st>=80: runs.append((r,st,pr+1)); st=w
        pr=w
npix=sum(b-a for _,a,b in runs); print(tag,'frames',f0,f1,'pixels',npix,'%.2f GB in %d reads'%(npix*c.nf*8/1e9,len(runs)),flush=True); stp=D+f'px_{tag}'; os.makedirs(stp,exist_ok=True)
def rd(j):
    r,a,b=j; g=f'{stp}/{r}_{a}_{b}_{f0}_{f1}.npy'
    if os.path.exists(g): return 1
    if time.time()-T0>TL: return 0
    o=c.off+8*c.nf*(r*c.nc+a); k=8*c.nf*(b-a)
    for z in range(3):
        try: q=urllib.request.urlopen(urllib.request.Request(c.u,headers={'Range':f'bytes={o}-{o+k-1}'}),timeout=40).read(); assert len(q)==k; break
        except Exception: q=None
    if q is None: return 0
    np.save(g,np.frombuffer(q,'>f4').reshape(b-a,c.nf,2)[:,f0:f1+1,0].astype(np.float32)); return 1
with ThreadPoolExecutor(2) as ex: d=sum(ex.map(rd,runs))
print('have',d,'of',len(runs),'reads, %.0f s'%(time.time()-T0)); json.dump(dict(f0=int(f0),f1=int(f1),runs=runs,done=d==len(runs)),open(D+f'meta_{tag}.json','w'))
