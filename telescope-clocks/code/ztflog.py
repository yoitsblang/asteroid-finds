"""Every ZTF exposure (IRSA image log, one quadrant) against the times reported to the Minor Planet Center for 11,018 asteroids."""
import urllib.request,urllib.parse,os,sys,glob,gzip,json,io,numpy as np,datetime as dt,csv
from concurrent.futures import ThreadPoolExecutor as TP
def part(a):
    p=f'clock/ztflog/{a}.csv'
    if not os.path.exists(p):
        u='https://irsa.ipac.caltech.edu/TAP/sync?'+urllib.parse.urlencode(dict(FORMAT='CSV',QUERY=f'SELECT obsjd,exptime FROM ztf.ztf_current_meta_sci WHERE ccdid=1 AND qid=1 AND obsjd BETWEEN {a} AND {a+60}'))
        for k in range(3):
            try: s=urllib.request.urlopen(urllib.request.Request(u,headers={'User-Agent':'research script'}),timeout=300).read().decode(); assert s.startswith('obsjd'); open(p,'w').write(s); break
            except Exception as e: print(a,repr(e)[:100],flush=True)
    return p
os.makedirs('clock/ztflog',exist_ok=True); P=list(TP(2).map(part,range(2458060,2460000,60))); L=np.unique(np.concatenate([np.loadtxt(p,delimiter=',',skiprows=1,ndmin=2).reshape(-1,2) for p in P if os.path.exists(p) and os.path.getsize(p)>30]),axis=0); print(len(L),'exposures',L[:,0].min(),L[:,0].max(),flush=True)
if not os.path.exists('clock/ztf_times.npy'):
    T=[]
    for i,f in enumerate(glob.glob('F:/Masses/obs/*/*.json.gz')):
        n=int(os.path.basename(f).split('.')[0])
        for r in json.load(gzip.open(f,'rt')):
            if r[9]=='I41' and r[0]>'2017': T.append((n,dt.datetime.fromisoformat(r[0].replace('Z','+00:00')).timestamp()/86400+2440587.5))
    np.save('clock/ztf_times.npy',np.array(T))
T=np.load('clock/ztf_times.npy'); T=T[(T[:,1]>L[0,0])&(T[:,1]<L[-1,0])]; j=np.searchsorted(L[:,0],T[:,1]+3/86400)-1; d=(T[:,1]-L[j,0])*86400; e=L[j,1]; ok=(d>-3)&(d<e+3); print(len(T),'reported times,',ok.sum(),'inside an exposure of the log',flush=True)
for y in (2018,2019,2020,2021,2022,2023):
    for h in ((0,6),(6,12)):
        a,b=[(dt.datetime(y+(m==12),m%12+1,1)-dt.datetime(2000,1,1,12)).total_seconds()/86400+2451545 for m in h]; w=ok&(T[:,1]>=a)&(T[:,1]<b)
        if w.sum()>50: print('%d %s: %6d times, exposure 30 s: %5.1f%% | reported minus start: median %+.2f s, 5 to 95%%: %+.2f to %+.2f | within 2 s of the start %5.1f%%, within 2 s of the middle %5.1f%%'%(y,'Jan-Jun' if h[0]==0 else 'Jul-Dec',w.sum(),100*(e[w]==30).mean(),np.median(d[w]),*np.percentile(d[w],[5,95]),100*(abs(d[w])<2).mean(),100*(abs(d[w]-e[w]/2)<2).mean()))
S=dt.datetime(2000,1,1,12); day=np.floor(T[:,1]).astype(int); w=ok&(abs(T[:,1]-2459210)<12)
for k in np.unique(day[w]): q=w&(day==k); print((S+dt.timedelta(days=int(k)-2451545)).date(),q.sum(),'near the start %d, near the middle %d'%((abs(d[q])<2).sum(),(abs(d[q]-e[q]/2)<2).sum()))
