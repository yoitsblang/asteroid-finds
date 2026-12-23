import sys; sys.path.insert(0,'F:/AsteroidPairs/tess'); from tessast import *; from spin import *; import csv
S=pickle.load(open('sect.pkl','rb')); R=[r for r in csv.DictReader(open('C:/Users/HP-Omen/Documents/Sky Hunt/release/fast-asteroids/fast_spinners.csv',encoding='utf8')) if (r['grade']=='secure')==(len(sys.argv)<3)]; R.sort(key=lambda r:r['published_spins_h']=='')
import psutil
RES=bool(os.environ.get('RESUME')); ME=psutil.Process()
os.makedirs('lc',exist_ok=True); vmax=float((sys.argv+["19.3"])[1])
for r in R:
    n=int(r['number']); f0=float(r['brightness_waves_per_day'])
    for s,a,b in S.get(r['number']) or []:
        if s>200: continue
        f=f'lc/{n}_{s}_{a}_{b}.pkl'
        if RES and os.path.exists(f): continue
        if ME.memory_info().vms>5e9: print('memory over 5 GB, restarting',flush=True); sys.exit(3)
        try:
            if os.path.exists(f): L=pickle.load(open(f,'rb'))
            else:
                c=Cube(s,a,b); j=2457000+np.nanmedian(c.t0); E=horizons(n,j-14,j+14,'2d')
                if np.nanmin(E[3])>vmax: print(n,s,'too faint V %.1f'%np.nanmin(E[3]),flush=True); continue
                L=curve(n,s,a,b); pickle.dump(L,open(f,'wb'))
            if L is None: print(n,s,a,b,'hardly on the chip',flush=True); continue
            t,y,w,m=clean(L); fr,P=scan(t,y,w); k=int(P.argmax()); D=1/(t[-1]-t[0]); o=abs(fr-f0)<1.5*D; Q=P.copy(); Q[abs(fr-fr[k])<3*D]=0
            print('   %d s%d  days %.1f points %d noise %.2f flux %.1f | BLIND BEST %.3f waves/day power %.1f (next %.1f) | ours %.3f: %s | published %s'%(n,s,t[-1]-t[0],len(t),1/np.sqrt(np.median(w)),m,fr[k],P[k],Q.max(),f0,'%.1f at %.3f'%(P[o].max(),fr[o][P[o].argmax()]) if o.any() else 'out of reach',r['published_spins_h']),flush=True)
        except Exception as e: print(n,s,a,b,'ERR',repr(e)[:150],flush=True)
print('DONE')
