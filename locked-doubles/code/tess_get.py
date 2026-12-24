import sys; sys.path.insert(0,'F:/AsteroidPairs/tess'); from tessast import *; import json,os,pickle
os.chdir('F:/Lopside/tess'); part=int(sys.argv[1]); W=[7065,4337,16941,1313,11911,761,6916,16974,3099,10913,101890][part::2]
for n in W:
    try: Q=[(int(x['sector']),int(x['camera']),int(x['ccd'])) for x in json.loads(get(f'https://mast.stsci.edu/tesscut/api/v0.1/moving_target/sector?obj_id={n}&obj_type=smallbody',n=3))['results']]
    except Exception as e: print(n,'ERR',repr(e)[:90],flush=True); continue
    print(n,Q,flush=True)
    for s,a,b in Q:
        g=f'lc/{n}_{s}_{a}_{b}.pkl'
        if os.path.exists(g) or s>200: continue
        try:
            c=Cube(s,a,b); j=2457000+np.nanmedian(c.t0); E=horizons(n,j-14,j+14,'2d'); v=np.nanmin(E[3])
            if v>18.3: print('  ',n,s,'too faint V %.1f'%v,flush=True); continue
            L=curve(n,s,a,b); pickle.dump(L,open(g,'wb')); print('  ',n,s,'V %.1f'%v,'none' if L is None else 'saved',flush=True)
        except Exception as e: print('  ',n,s,'ERR',repr(e)[:110],flush=True)
print('DONE')
