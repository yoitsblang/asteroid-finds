"""fetch only: pixels along the track, each pixel kept only near the passage. usage: fetch.py n s cam ccd [hw]"""
import sys,os; sys.dont_write_bytecode=True; sys.path.insert(0,'F:/AsteroidPairs/tess')
import numpy as np,pickle,time,urllib.parse
from tessast import Cube,get
from concurrent.futures import ThreadPoolExecutor
n,s,cam,ccd=(int(v) for v in sys.argv[1:5]); hw=int(sys.argv[5]) if len(sys.argv)>5 else 7
def hz(n,j0,j1,typ):
    q={'format':'text','COMMAND':f"'{n};'",'CENTER':"'500@-95'",'START_TIME':f"'JD{j0:.4f}'",'STOP_TIME':f"'JD{j1:.4f}'",'STEP_SIZE':"'30m'",'CSV_FORMAT':'YES'}
    if typ=='O': q|={'QUANTITIES':"'1,9,20,43'",'ANG_FORMAT':'DEG','CAL_FORMAT':'JD','EPHEM_TYPE':'OBSERVER','EXTRA_PREC':'YES'}
    else: q|={'EPHEM_TYPE':'VECTORS','REF_PLANE':'ECLIPTIC','VEC_TABLE':'1','OUT_UNITS':'AU-D','VEC_CORR':'LT','TIME_TYPE':'UT','CENTER':"'500@10'" if typ=='S' else "'500@-95'"}
    t=get('https://ssd.jpl.nasa.gov/api/horizons.api?'+urllib.parse.urlencode(q)).decode()
    if '$$SOE' not in t: print(t[-400:]); raise SystemExit
    b=t[t.find('$$SOE')+5:t.find('$$EOE')].strip().split('\n'); return [[x.strip() for x in l.split(',')] for l in b]
c=Cube(s,cam,ccd); t=(c.t0+c.t1)/2; g=np.isfinite(t)&(t>0); tt=np.interp(np.arange(len(t)),np.where(g)[0],t[g]); jd=tt-np.nan_to_num(c.bc)+2457000-69.184/86400
ok=g&(c.q==0); print('frames',len(t),'ok',ok.sum(),'span',jd[0],jd[-1],flush=True)
O=hz(n,jd[0]-.05,jd[-1]+.05,'O'); a=np.array([(float(r[0]),float(r[3]),float(r[4]),float(r[5]) if r[5]!='n.a.' else np.nan,float(r[7])) for r in O]).T
V=np.array([[float(r[0])]+[float(x) for x in r[2:5]] for r in hz(n,jd[0]-.05,jd[-1]+.05,'V')]); H=np.array([[float(r[0])]+[float(x) for x in r[2:5]] for r in hz(n,jd[0]-.05,jd[-1]+.05,'S')])
I=lambda k:np.interp(jd,a[0],a[k]); x,y=c.px(I(1),I(2)); X=lambda T:np.stack([np.interp(jd,T[:,0],T[:,i]) for i in(1,2,3)],1)
ins=(x>hw+1)&(x<c.nc-hw-2)&(y>hw+1)&(y<c.nr-hw-2); f0,f1=np.where(ins)[0][[0,-1]]
print('x %.0f %.0f y %.0f %.0f'%(x[f0],x[f1],y[f0],y[f1]),'V',np.nanmin(I(3)[ins]),np.nanmax(I(3)[ins]),'inside frames',ins.sum(),flush=True)
ext={}
for xx,yy in {(int(round(p)),int(round(q))) for p,q in zip(x[f0:f1+1],y[f0:f1+1])}:
    for r in range(yy-hw,yy+hw+1): l=ext.setdefault(r,[xx-hw,xx+hw]); l[0]=min(l[0],xx-hw); l[1]=max(l[1],xx+hw)
npx=sum(b-a_+1 for a_,b in ext.values()); print('pixels',npx,'GB %.2f'%(npx*c.nf*8/1e9),flush=True)
dt=np.median(np.diff(tt)); W=int(float(os.environ.get("WIN","1.3"))/dt); row=np.empty(npx,int); col=np.empty(npx,int); J=[]; k=0
for r,(a_,b) in sorted(ext.items()):
    row[k:k+b-a_+1]=r; col[k:k+b-a_+1]=np.arange(a_,b+1)
    for z in range(a_,b+1,60): J.append((r,z,min(b+1,z+60),k+z-a_))
    k+=b-a_+1
# for each pixel: frame of nearest passage
near=np.empty(npx,int); fs=np.arange(f0,f1+1,max(1,int(.02/dt)))
for i in range(0,npx,2000): near[i:i+2000]=fs[np.argmin((x[fs][None]-col[i:i+2000,None])**2+(y[fs][None]-row[i:i+2000,None])**2,1)]
s0=np.clip(near-W,0,max(0,c.nf-2*W-1)); L=min(c.nf,2*W+1); P=np.empty((npx,L),np.float32); t0=time.time(); done=[0]
def job(j):
    r,a_,b,k=j; o=c.off+8*c.nf*(r*c.nc+a_); d=np.frombuffer(get(c.u,o,o+8*c.nf*(b-a_)),'>f4').reshape(b-a_,c.nf,2)[:,:,0]
    for i in range(b-a_): q=s0[k+i]; P[k+i]=d[i,q:q+L]
    done[0]+=1
    if done[0]%100==0: print(done[0],len(J),'%.0f s'%(time.time()-t0),flush=True)
with ThreadPoolExecutor(2) as ex: list(ex.map(job,J))
np.savez(f'F:/Lopside/referee2/px_{n}_{s}_{cam}_{ccd}.npz',P=P,row=row,col=col,s0=s0,jd=jd,ok=ok,q=c.q,x=x,y=y,ins=ins,V=I(3),delta=I(4),phase=np.interp(jd,a[0],np.array([float(r[-2]) if r[-1]=='' else float(r[-1]) for r in O])),obs=X(V),sun=X(H),dt=dt)
print('saved',P.shape,'%.0f s'%(time.time()-t0))
