import sys; sys.path[:0]=['F:/AsteroidPairs/tess','F:/Moons/tess','F:/Lopside']; from tessast import *; import json,os,pickle,glob,importlib.util,urllib.parse
os.chdir('F:/Lopside/tess'); os.makedirs('eq',exist_ok=True); part=int(sys.argv[1]); L=[]
for f in sorted(glob.glob('F:/Lopside/wide/*.pkl')): L+=pickle.load(open(f,'rb'))
g=np.load('F:/Lopside/gmag.npy') if os.path.exists('F:/Lopside/gmag.npy') else None; G={int(a):b for a,b in g}
s=importlib.util.spec_from_file_location('lopslc','F:/Lopside/lc.py'); m=importlib.util.module_from_spec(s); s.loader.exec_module(m)
C={}
for l in L: C.setdefault(l['u'],[]).append(l)
W=[max(v,key=lambda l:-l['ph'][0]) for u,v in C.items() if max(l['c2'] for l in v)<6 and 15<=v[0]['P']<=60 and v[0]['ax'][0]/v[0]['ax'][1]>1.25 and G.get(u,99)<17.3]
EQ=json.load(open('F:/Lopside/equal.json')); W=[min(C[u],key=lambda l:l['ph'][0]) for u in EQ]; print('controls to look at',len(W)); t0=time.time(); W=W[part::2]
def vec(n,j):
    q={'format':'text','COMMAND':f"'{n};'",'CENTER':"'500@399'",'EPHEM_TYPE':'VECTORS','REF_PLANE':"'FRAME'",'START_TIME':f"'JD{j:.4f}'",'STOP_TIME':f"'JD{j+1:.4f}'",'STEP_SIZE':"'1d'",'VEC_TABLE':"'1'",'CSV_FORMAT':'YES','OUT_UNITS':"'KM-S'"}
    t=get('https://ssd.jpl.nasa.gov/api/horizons.api?'+urllib.parse.urlencode(q)).decode(); b=t[t.find('$$SOE')+5:t.find('$$EOE')].strip().split('\n')[0].split(','); return np.array([float(x) for x in b[2:5]])
for l in W:
    if time.time()-t0>float(sys.argv[2]): break
    n=l['u']
    try: Q=[(int(x['sector']),int(x['camera']),int(x['ccd'])) for x in json.loads(get(f'https://mast.stsci.edu/tesscut/api/v0.1/moving_target/sector?obj_id={n}&obj_type=smallbody',n=2))['results'] if int(x['sector'])<200]
    except Exception as e: print(n,'ERR',repr(e)[:60],flush=True); continue
    for s_,a,b in Q:
        try:
            j=2458339+(s_-1)*27.3 if s_<56 else 2459825+(s_-56)*27.3; v=vec(n,j); la=np.degrees(np.arcsin(-(v/np.linalg.norm(v))@m.frame(l['lam'],l['bet'])[:,2]))
            if abs(la)>10: continue
            c=Cube(s_,a,b); j=2457000+np.nanmedian(c.t0); E=horizons(n,j-14,j+14,'2d'); V=np.nanmin(E[3])
            if V>17.8: continue
            x=curve(n,s_,a,b,verbose=False,cap=.4); pickle.dump(x,open(f'eq/{n}_{s_}_{a}_{b}.pkl','wb')); print(n,s_,'P %.1f lat %.0f V %.1f'%(l['P'],la,V),'none' if x is None else 'saved',flush=True)
        except Exception as e: print(n,s_,'ERR',repr(e)[:80],flush=True)
print('DONE')
