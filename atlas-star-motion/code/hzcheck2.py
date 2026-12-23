"""Independent of my orbits: ATLAS and Rubin positions minus JPL Horizons (astrometric RA/Dec for the station), 2025.0 to 2026.9. 120 random asteroids, up to 60 pictures each"""
import json,gzip,glob,random,urllib.request,urllib.parse,numpy as np,time,pickle,concurrent.futures as cf,os,sys
from datetime import datetime
random.seed(11); F=sorted(glob.glob('obs/*/*.json.gz')); random.shuffle(F); jd=lambda s:datetime.fromisoformat(s.replace('Z','+00:00')).timestamp()/86400+2440587.5
def one(a):
    f,st=a; n=int(os.path.basename(f)[:-8]); L=[q for q in json.load(gzip.open(f,'rt')) if q[9]==st and q[0]>'2025' and q[1] and q[2]]
    if len(L)<12: return []
    random.Random(n).shuffle(L); L=sorted(L[:60],key=lambda q:q[0]); T={'%.7f'%jd(q[0]):q for q in L}
    p={'format':'text','COMMAND':f"'{n};'",'OBJ_DATA':'NO','MAKE_EPHEM':'YES','EPHEM_TYPE':'OBSERVER','CENTER':f"'{st}@399'",'TLIST':' '.join("'%s'"%t for t in T),'TLIST_TYPE':'JD','TIME_TYPE':'UT','QUANTITIES':"'1'",'ANG_FORMAT':'DEG','EXTRA_PREC':'YES','CSV_FORMAT':'YES','CAL_FORMAT':'JD'}
    for k in range(3):
        try: x=urllib.request.urlopen(urllib.request.Request('https://ssd.jpl.nasa.gov/api/horizons.api?'+urllib.parse.urlencode(p)),timeout=60).read().decode(); break
        except Exception as e: x=repr(e); time.sleep(3)
    if '$$SOE' not in x: print(n,x[-150:].replace('\n',' ')); return []
    o=[]
    for l in x.split('$$SOE')[1].split('$$EOE')[0].strip().split('\n'):
        c=l.split(','); 
        q=min(L,key=lambda q:abs(jd(q[0])-float(c[0]))); ra,de=float(c[3]),float(c[4]); d=((float(q[1])-ra+180)%360-180)*np.cos(np.radians(de))*3.6e6; o.append((n,jd(q[0]),d,(float(q[2])-de)*3.6e6,ra,de))
    return o
R={}
for st,k in (('T05',330),('W68',330)):
    with cf.ThreadPoolExecutor(2) as p: r=list(p.map(one,[(f,st) for f in F[150:150+k]]))
    R[st]=np.array([x for y in r for x in y]); print(st,len(R[st]),'positions',sum(len(y)>0 for y in r),'asteroids',flush=True)
pickle.dump(R,open('hz2.pkl','wb'))
