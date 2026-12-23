"""Look for DECam pictures of brightened asteroids during their event and run the tail test. usage: cand.py ; prints one line per picture"""
import subprocess,sys,re,datetime as dt,urllib.request,concurrent.futures as cf,os,time
os.chdir('F:/AsteroidPairs/comet'); env=dict(os.environ,PYTHONIOENCODING='utf8',OPENBLAS_NUM_THREADS='1'); PY=['py','-3.12','-W','ignore']
T=subprocess.run(PY+['event4.py','45'],capture_output=True,text=True,env=env,timeout=200).stdout; C=[]
for l in T.split('\n'):
    m=re.match(r'(\d+)\s+score',l)
    if m and int(m[1]) not in(2060,60558,6478,273021): D=re.findall(r'(20\d\d-\d\d-\d\d) -',l); C.append((int(m[1]),dt.date.fromisoformat(D[0])-dt.timedelta(20),dt.date.fromisoformat(D[-1])+dt.timedelta(100)))
def ss(c):
    n,a,b=c; u=f"https://www.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/cadcbin/ssos/ssosclf.pl?lang=en&object={n}&search=bynameHorizons&epoch1={a.year}+{a.month:02d}+{a.day:02d}&epoch2={b.year}+{b.month:02d}+{b.day:02d}&eellipse=&eunits=arcseconds&extres=no&xyres=no&format=tsv"
    for k in range(3):
        try: s=urllib.request.urlopen(urllib.request.Request(u,headers={'User-Agent':'Mozilla/5.0'}),timeout=100).read().decode(errors='replace'); break
        except Exception as e: s=''; time.sleep(3)
    L=[x.split('\t') for x in s.split('\n')[1:]]; P={}; other=set()
    for x in L:
        if len(x)<9: continue
        if 'DECam' in x[7]:
            if '_oo' in x[0]: P.setdefault(round(float(x[1]),4),(float(x[3]),x[2],x[0].split()[-1],float(x[1])))
        elif x[7].split('/')[0] in('Subaru','CFHT','Gemini','VLT','ESO-VST'): other.add((x[7],int(float(x[1]))))
    P=sorted(P.values(),reverse=True); P=[p for p in P if p[1] not in('u',) and p[0]>=20][:4]; print(n,a,b,'DECam',[(p[0],p[1],round(p[3],2)) for p in P],'other',sorted(other)[:4],flush=True); return [(n,)+p for p in P]
def one(p):
    n,e,b,m,j=p; lab=f'c_{j:.3f}{b[0]}'; q=lambda a,t=300: subprocess.run(PY+a,capture_output=True,text=True,env=env,timeout=t)
    try:
        r=q(['decam_get.py',str(n),m,str(j),str(e),lab]).stdout; k=re.search(r'LOOK (\S+) (\S+) (\S+)',r)
        if not k: return f'{n} {lab} fetch failed'
        s=re.search(r'V ([\d.]+) antisun (\S+) behind (\S+)',r); q(['decam_look.py',k[1],k[2],k[3],f'img/dc_{n}_{lab}'])
        if not os.path.exists(f'img/dc_{n}_{lab}.npz'): return f'{n} {lab} between chips'
        g=q(['decam_measure.py',f'img/dc_{n}_{lab}.npz']); o=g.stdout; a=re.search(r'off by ([\d.]+)',o); z=re.search(r'strongest direction (\d+) \(refined (\d+)\), ([\d.-]+) sigma, ([\d.-]+)',o); w=re.search(r'light: \[(.*?)\]',o,re.S)
        return f'{n} {lab} V {s[1]} antisun {float(s[2]):.0f} behind {float(s[3]):.0f} | off {a and a[1]}" | direction {z and z[2]} {z and z[3]} sigma share {z and z[4]} | stars {w and w[1][:70]}' if z else f'{n} {lab} V {s[1]} measure failed {g.stderr[-80:]!r}'
    except Exception as x: return f'{n} {lab} ERR {x!r}'[:150]
with cf.ThreadPoolExecutor(3) as p: J=[x for r in p.map(ss,C) for x in r]
print('pictures to test',len(J),flush=True)
with cf.ThreadPoolExecutor(2) as p:
    for l in p.map(one,J): print(l,flush=True)
print('DONE')
