import sys; sys.path.insert(0,'F:/AsteroidPairs/tess')
from tessast import *
from spin import *
import json,os,pickle,psutil
S=json.load(open('F:/Moons/ps1_strict.json')); d={x['n']:x for x in json.load(open('F:/Moons/ps1_cv.json'))}; W=[k for k in json.load(open('F:/Moons/secure1.json')) if d[k]['P']<14]+[3626,16941,1965,5084,3457,1058,2316,7065]; W=list(dict.fromkeys(W)); f='sect.pkl'; Q=pickle.load(open(f,'rb')) if os.path.exists(f) else {}; os.makedirs('lc',exist_ok=True); part=int(sys.argv[1])
for i,n in enumerate(W):
    if i%2!=part: continue
    if n not in Q:
        try: Q[n]=[(int(x['sector']),int(x['camera']),int(x['ccd'])) for x in json.loads(get(f'https://mast.stsci.edu/tesscut/api/v0.1/moving_target/sector?obj_id={n}&obj_type=smallbody',n=3))['results']]; pickle.dump(Q,open('sect%d.pkl'%part,'wb'))
        except Exception as e: print(n,'ERR',repr(e)[:80],flush=True); continue
    print(n,Q[n],flush=True)
    for s,a,b in Q[n]:
        g=f'lc/{n}_{s}_{a}_{b}.pkl'
        if os.path.exists(g) or s>200: continue
        if psutil.Process().memory_info().vms>5e9: print('memory'); sys.exit(3)
        try:
            c=Cube(s,a,b); j=2457000+np.nanmedian(c.t0); E=horizons(n,j-14,j+14,'2d'); v=np.nanmin(E[3])
            if v>18.3: print('  ',n,s,'too faint V %.1f'%v,flush=True); continue
            L=curve(n,s,a,b); pickle.dump(L,open(g,'wb'))
            if L is None: print('  ',n,s,'hardly on the chip'); continue
            t,y,w,m=clean(L); print('  ',n,s,'V %.1f days %.1f points %d noise %.3f flux %.0f'%(v,t[-1]-t[0],len(t),1/np.sqrt(np.median(w)),m),flush=True)
        except Exception as e: print('  ',n,s,'ERR',repr(e)[:120],flush=True)
print('DONE')
