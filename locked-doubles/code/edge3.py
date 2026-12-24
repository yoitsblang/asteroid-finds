"""next side-view seasons of every pair on the list, with the axis fitted to all telescopes (JPL Horizons, one at a time)"""
import sys,os,json,csv,urllib.parse,datetime,time,numpy as np; A0=sys.argv[:]
exec(open('F:/Lopside/sheet.py',encoding='utf8').read().split("P=[]\n")[0].replace("out=sys.argv[1]; NN=[int(x) for x in sys.argv[2].split(',')]; ",""))
exec(open('F:/Lopside/mklist.py',encoding='utf8').read().split("if __name__=='__main__':")[0])
sys.path[:0]=['F:/AsteroidPairs/tess','F:/Lopside']; from tessast import get
def hz(q):
    t=get('https://ssd.jpl.nasa.gov/api/horizons.api?'+urllib.parse.urlencode(q)).decode(); return [l.split(',') for l in t[t.find('$$SOE')+5:t.find('$$EOE')].strip().split('\n')]
F='F:/Lopside/seasons.json'; R=json.load(open(F)) if os.path.exists(F) else {}; T0=time.time()
for o in NEW:
    u=o['u']
    if o['cls']=='open' or str(u) in R or time.time()-T0>float(A0[1]): continue
    ns=load(u); f=ns['OUT'][best(ns)][0]; n=ns['M_']@ns['Rm'](f[2:4])[:,2]; tilt=float(np.degrees(np.arccos(min(1,ns['Rm'](f[2:4])[2,2]))))
    b=dict(format='text',COMMAND=f"'{u};'",START_TIME="'2026-12-24'",STOP_TIME="'2033-01-01'",STEP_SIZE="'10d'",CSV_FORMAT='YES'); V=lambda c:np.array([[float(x) for x in r[2:5]] for r in hz(dict(b,CENTER=f"'{c}'",EPHEM_TYPE='VECTORS',REF_PLANE="'FRAME'",VEC_TABLE="'1'",OUT_UNITS="'KM-S'"))]); s,e=V('500@10'),V('500@399'); q=hz(dict(b,CENTER="'500@399'",EPHEM_TYPE='OBSERVER',QUANTITIES="'9,23'",CAL_FORMAT='JD')); jd=np.array([float(r[0]) for r in q]); mag=np.array([float(r[3]) for r in q]); el=np.array([float(r[5]) for r in q])
    L=lambda v:np.degrees(np.arcsin(-(v/np.linalg.norm(v,axis=1)[:,None])@n)); mid=(L(e)+L(s))/2; ok=(abs(mid)<8)&(el>75); d=lambda j:(datetime.datetime(2000,1,1,12)+datetime.timedelta(days=j-2451545)).strftime('%b %Y'); i=0; S=[]
    while i<len(ok):
        if ok[i]:
            k=i
            while k+1<len(ok) and ok[k+1]: k+=1
            S.append([d(jd[i]),d(jd[k]),round(float(mag[i:k+1].min()),1),round(float(abs(mid[i:k+1]).min()),1)]); i=k
        i+=1
    R[str(u)]=dict(tilt=round(tilt,1),seasons=S); print(u,'tilt %.1f'%tilt,S[:3],flush=True); json.dump(R,open(F,'w'))
