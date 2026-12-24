"""Outside check: fast asteroids near Earth. MPC positions of a few stations against JPL Horizons."""
import json,urllib.request,urllib.parse,re,time,sys,os,datetime as dt,numpy as np
from concurrent.futures import ThreadPoolExecutor as T
ST=('P07','327','I41','F51','704','V00'); d=json.load(open('clock/cad2.json')); ev={}
for r in d['data']:
    if r[0].isdigit(): ev.setdefault(r[0],[]).append(float(r[2]))
def http(u,data=None,m='GET'):
    for k in range(4):
        try: return urllib.request.urlopen(urllib.request.Request(u,data=data,method=m,headers={'Content-Type':'application/json','User-Agent':'research script'}),timeout=90).read().decode()
        except Exception as e: er=repr(e); time.sleep(4*(k+1))
    return 'ERR '+er
def obs(n):
    p=f'clock/nea2/{n}.json'
    if not os.path.exists(p):
        s=http('https://data.minorplanetcenter.net/api/get-obs',json.dumps(dict(desigs=[n],output_format=['ADES_DF'])).encode(),'GET')
        if s[:3]=='ERR': return n,s
        q=json.loads(s); q=q[0]['ADES_DF'] if isinstance(q,list) else q; o=[]
        for r in q:
            if r.get('stn') in ST and r.get('obstime') and r.get('ra'):
                t=dt.datetime.fromisoformat(r['obstime'].replace('Z','+00:00')).timestamp()/86400+2440587.5
                if min(abs(t-e) for e in ev[n])<30: o.append([r['stn'],t,float(r['ra']),float(r['dec']),r.get('astcat'),r.get('obstime')])
        json.dump(o,open(p,'w'))
    return n,json.load(open(p))
def hz(a):
    n,s,o=a; out=[]
    for i in range(0,len(o),40):
        q=o[i:i+40]; u='https://ssd.jpl.nasa.gov/api/horizons.api?'+urllib.parse.urlencode(dict(format='text',COMMAND=f"'{n};'",OBJ_DATA='NO',MAKE_EPHEM='YES',EPHEM_TYPE='OBSERVER',CENTER=f"'{s}@399'",TLIST="'"+' '.join('%.8f'%x[1] for x in q)+"'",TLIST_TYPE='JD',TIME_TYPE='UT',QUANTITIES="'1,3'",ANG_FORMAT='DEG',EXTRA_PREC='YES',CSV_FORMAT='YES',CAL_FORMAT='JD',TIME_DIGITS='FRACSEC'))
        t=http(u); m=re.search(r'\$\$SOE(.*?)\$\$EOE',t,re.S)
        if not m: print('horizons',n,s,t[-200:].replace('\n',' '),flush=True); continue
        for l in m[1].strip().split('\n'):
            f=[z.strip() for z in l.split(',')]; jd=float(f[0]); x=min(q,key=lambda z:abs(z[1]-jd))
            if abs(x[1]-jd)*86400>.01: continue
            ra,de,vr,vd=[float(z) for z in f if re.fullmatch(r'-?\d+\.\d+',z)][1:5] if False else [float(z) for z in f[3:7]]
            out.append([int(n),ST.index(s),x[1],((x[2]-ra+180)%360-180)*3600*np.cos(np.radians(de)),(x[3]-de)*3600,vr/3600,vd/3600])
    return out
if __name__=='__main__':
    with T(3) as ex: O=dict(ex.map(obs,ev))
    bad=[n for n in O if isinstance(O[n],str)]; print(len(O),'asteroids, failed',len(bad),bad[:3] and O[bad[0]]); J=[]
    for n,o in O.items():
        if isinstance(o,str): continue
        for s in ST:
            q=[x for x in o if x[0]==s]
            if q: J.append((n,s,q[:200]))
    print(len(J),'groups',sum(len(j[2]) for j in J),'positions',flush=True)
    with T(2) as ex: R=[r for a in ex.map(hz,J) for r in a]
    np.save('clock/nea2.npy',np.array(R)); print('DONE',len(R))
