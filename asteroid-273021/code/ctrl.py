"""Same one-sided light test on other asteroids in the same exposures. usage: ctrl.py N DATE..."""
from wedge import *; from look import get,S as SITE; import glob,pickle
sys.path.insert(0,'F:/AsteroidPairs/tess')
def eph(n,ts):
    q={'format':'text','COMMAND':f"'{n};'",'OBJ_DATA':'NO','MAKE_EPHEM':'YES','EPHEM_TYPE':'OBSERVER','CENTER':"'G96'",'TLIST':' '.join("'%.6f'"%t for t in ts),'QUANTITIES':"'1,9,27'",'ANG_FORMAT':'DEG','CSV_FORMAT':'YES','TIME_TYPE':'UT'}
    import urllib.parse
    s=urllib.request.urlopen('https://ssd.jpl.nasa.gov/api/horizons.api?'+urllib.parse.urlencode(q),timeout=60).read().decode(); L=s.split('$$SOE')[1].split('$$EOE')[0].strip().split('\n'); o=[]
    for l in L: c=[x.strip() for x in l.split(',')]; o.append([float(c[3]),float(c[4]),float(c[5])]+[float(x) for x in c[7:9]])
    return np.array(o)
def others(D,n,lo,hi,mx):
    ts=np.array(sorted([ (t0+2400000.5) for t0 in [ (x['mjd_start']+x['mjd_stop'])/2 for x in D]])); found={}
    for c in range(18):
        A=np.load(f'F:/AsteroidPairs/bulk/phot/{c:03d}.npy',mmap_mode='r'); g=np.nonzero((np.asarray(A['s'])==8)&(abs(np.asarray(A['t'])-ts[0])<.0006))[0]
        for k in g:
            if A['n'][k]!=n and lo<A['m'][k]<hi: found[int(A['n'][k])]=float(A['m'][k])
    return ts,dict(sorted(found.items(),key=lambda x:x[1])[:mx])
if __name__=='__main__':
    n=int(sys.argv[1]); A_,_,_=get(n); g_=A_['s']==8; TT,TM=A_['t'][g_],A_['m'][g_]; R_={}; f=f'ctrl_{n}.pkl'; R_=pickle.load(open(f,'rb')) if os.path.exists(f) else {}
    G=collections.defaultdict(list)
    for x in sorted(images(n),key=lambda x:x['date']): G[x['date'][:10]].append(x)
    for d in sys.argv[2:]:
        D=G[d]; md=[m for t,m in zip(TT,TM) if abs(t-(D[0]['mjd_start']+2400000.5))<.6]; md=float(np.median(md)) if md else D[0]['vmag']-.5; ts,F=others(D,n,md-.35,md+.35,45); print(d,'around mag %.1f:'%md,len(F),'other asteroids in the first exposure',flush=True)
        def one(m):
            try:
                E=eph(m,ts); X=[]
                for x,e in zip(D,E):
                    y=dict(x); y['ra'],y['dec']=e[0],e[1]; y['vmag']=e[2]; y['product_id']=x['product_id']; y['cutout_url']=re.sub(r'ra=[-\d.]+&dec=[-\d.]+','ra=%.5f&dec=%.5f'%(e[0],e[1]),x['cutout_url']); X.append(y); 
                for y in X: fetch(y)
                pa=np.degrees(np.arctan2((E[0,0]-E[-1,0])*np.cos(np.radians(E[0,1])),E[0,1]-E[-1,1]))%360  # opposite of sky motion
                v=E[0,4]; z=nightset(m,X,v); return m,E,z,pa,v
            except Exception as ex: return m,repr(ex)[:80],None,0,0
        with cf.ThreadPoolExecutor(3) as p: O=list(p.map(one,F))
        L=[]
        for m,E,z,pa,v in O:
            if z is None: print('   ',m,'no use',E if isinstance(E,str) else ''); continue
            a,s,T,M,x=z; L.append((m,F[m],a[0],a[1],a[2],v)); print('  %-7d mag %.1f wedge %+.3f core %.0f behind-on-orbit %.0f | %s'%(m,F[m],a[0],a[1],v,a[2].round(2)),flush=True)
        R_[d]=L; pickle.dump(R_,open(f,'wb')); w=np.array([l[2] for l in L]); print(d,'others: n %d mean %+.3f median %+.3f sd %.3f'%(len(w),w.mean(),np.median(w),1.4826*np.median(abs(w-np.median(w)))),flush=True)
