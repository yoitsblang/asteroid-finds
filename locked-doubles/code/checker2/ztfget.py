import numpy as np,sys,urllib.parse; sys.dont_write_bytecode=True; sys.path.insert(0,'F:/AsteroidPairs/tess'); from tessast import get
import os,time
def hzv(n,j0,j1,center,step='1d'):
    q={'format':'text','COMMAND':f"'{n};'",'CENTER':f"'{center}'",'START_TIME':f"'JD{j0:.4f}'",'STOP_TIME':f"'JD{j1:.4f}'",'STEP_SIZE':f"'{step}'",'CSV_FORMAT':'YES','EPHEM_TYPE':'VECTORS','REF_PLANE':'ECLIPTIC','VEC_TABLE':'1','OUT_UNITS':'AU-D','VEC_CORR':'LT','TIME_TYPE':'UT'}
    t=get('https://ssd.jpl.nasa.gov/api/horizons.api?'+urllib.parse.urlencode(q)).decode(); b=t[t.find('$$SOE')+5:t.find('$$EOE')].strip().split('\n'); return np.array([[float(r[0])]+[float(x) for x in r[2:5]] for r in (l.split(',') for l in b)])
from scipy.interpolate import CubicSpline
for n in [int(v) for v in sys.argv[1:]]:
    d=np.load(f'F:/Lopside/ztf/all/{n}.npy',allow_pickle=True); print(n,d.shape,d.dtype,d[:3])
    d=np.array([[float(x) for x in r] for r in d]); 
    j=d[:,0]+15/86400; a,b=j.min()-3,j.max()+3; O=hzv(n,a,b,'I41'); S=hzv(n,a,b,'500@10'); time.sleep(1); ob=CubicSpline(O[:,0],O[:,1:])(j); su=CubicSpline(S[:,0],S[:,1:])(j); D=np.linalg.norm(ob,axis=1); r=np.linalg.norm(su,axis=1); al=np.degrees(np.arccos((ob*su).sum(1)/D/r))
    np.savez(f'z_{n}.npz',t=j-D*499.004784/86400,m=d[:,1]-5*np.log10(D*r),e=d[:,2],b=d[:,3].astype(int),al=al,E=-ob/D[:,None],S=-su/r[:,None]); print(n,len(j),'years',(j.min()-2451545)/365.25+2000,(j.max()-2451545)/365.25+2000,'phase',al.min().round(1),al.max().round(1),np.bincount(d[:,3].astype(int)))
