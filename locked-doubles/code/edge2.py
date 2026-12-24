"""when are they seen edge-on in 2027 to 2030, and how bright"""
import sys,json,urllib.parse,pickle,datetime,csv,numpy as np; sys.path[:0]=['F:/AsteroidPairs/tess','F:/Lopside']; from tessast import get; from lc import frame
import glob
B={}
for f_ in sorted(glob.glob('F:/Lopside/wide/*.pkl')):
    for l in pickle.load(open(f_,'rb')): B[int(l['u'])]=l if int(l['u']) not in B or l['ph'][0]<B[int(l['u'])]['ph'][0] else B[int(l['u'])]; out=[]
def hz(q):
    t=get('https://ssd.jpl.nasa.gov/api/horizons.api?'+urllib.parse.urlencode(q)).decode(); return [l.split(',') for l in t[t.find('$$SOE')+5:t.find('$$EOE')].strip().split('\n')]
for u in [int(x) for x in sys.argv[1:]]:
    b=dict(format='text',COMMAND=f"'{u};'",START_TIME="'2026-12-24'",STOP_TIME="'2033-01-01'",STEP_SIZE="'10d'",CSV_FORMAT='YES'); V=lambda c:np.array([[float(x) for x in r[2:5]] for r in hz(dict(b,CENTER=f"'{c}'",EPHEM_TYPE='VECTORS',REF_PLANE="'FRAME'",VEC_TABLE="'1'",OUT_UNITS="'KM-S'"))]); s,e=V('500@10'),V('500@399'); o=hz(dict(b,CENTER="'500@399'",EPHEM_TYPE='OBSERVER',QUANTITIES="'9,23'",CAL_FORMAT='JD')); jd=np.array([float(r[0]) for r in o]); mag=np.array([float(r[3]) for r in o]); el=np.array([float(r[5]) for r in o]); n=frame(B[u]['lam'],B[u]['bet'])[:,2]; L=lambda v:np.degrees(np.arcsin(-(v/np.linalg.norm(v,axis=1)[:,None])@n)); le,ls=L(e),L(s); mid=(le+ls)/2; ok=(abs(mid)<8)&(el>75); d=lambda j:(datetime.datetime(2000,1,1,12)+datetime.timedelta(days=j-2451545)).strftime('%b %Y'); i=0
    while i<len(ok):
        if ok[i]:
            k=i
            while k+1<len(ok) and ok[k+1]: k+=1
            m=i+int(np.argmin(mag[i:k+1])); print(u,d(jd[i]),'to',d(jd[k]),'V %.1f'%mag[i:k+1].min(),'at',d(jd[m]),'off edge %.0f to %.0f'%(mid[i],mid[k])); out.append([u,B[u]['P'],d(jd[i]),d(jd[k]),round(float(mag[i:k+1].min()),1),round(float(abs(mid[i:k+1]).min()),1)]); i=k
        i+=1
f=csv.writer(open('F:/Lopside/when_new.csv','w',newline='')); f.writerow('number,turn_h,from,to,brightest_V,closest_to_edge_on_deg'.split(',')); f.writerows(out)
