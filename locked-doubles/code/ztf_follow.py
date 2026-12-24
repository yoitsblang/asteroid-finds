"""for every farm hit: TESS months close to edge-on (cand.py), then multi.py over distance; results to follow.txt. follow.py MAXSECONDS"""
import subprocess as sp,pickle,glob,os,time,sys,re
t0=time.time(); MAX=float(sys.argv[1]); os.environ.update(OMP_NUM_THREADS='1',SCAN='1'); py=[sys.executable,'-X','utf8','-W','ignore']; SK={1365,6674,9670,49938,16941,6916}; DN='F:/Lopside/ztf/follow_done.pkl'; done=pickle.load(open(DN,'rb')) if os.path.exists(DN) else {}
while time.time()-t0<MAX:
    R={}
    for f in glob.glob('F:/Lopside/ztf/farm*.pkl'):
        try: R.update({k:v for k,v in pickle.load(open(f,'rb')).items() if isinstance(v,dict)})
        except Exception: pass
    L=[r for u,r in R.items() if u not in done and u not in SK and r['gain']>35 and r['wrong']<r['gain']/3 and r['nights']>=3 and r['k']>=.38]; L.sort(key=lambda r:-r['gain'])
    if not L: time.sleep(30); continue
    sp.run(py+['F:/Lopside/bigadd.py'],capture_output=True,timeout=120)
    u=L[0]['u']; o=''
    try: o=sp.run(py+['cand.py','0','240',str(u)],cwd='F:/Lopside/tess',env=dict(os.environ,LAT='14',VMAX='18.4'),capture_output=True,text=True,timeout=300).stdout
    except Exception as e: o=repr(e)[:80]
    F=sorted(os.path.basename(f)[:-4] for f in glob.glob(f'F:/Lopside/tess/cand/{u}_*.pkl') if os.path.getsize(f)>2000)
    for f in F:
        if not os.path.exists(f'F:/Lopside/tess/lc/{f}.pkl'): open(f'F:/Lopside/tess/lc/{f}.pkl','wb').write(open(f'F:/Lopside/tess/cand/{f}.pkl','rb').read())
    P=L[0]['P']; phys=[(r*1000*6.674e-11*(P*3600)**2/9.42478)**(1/3) for r in(.8,1.6,2.6)]; ds='touch,'+','.join('%.1f'%x for x in phys)
    try: m=sp.run(py+['multi.py',str(u),ds]+F,cwd='F:/Lopside/ztf',capture_output=True,text=True,timeout=300); m=m.stdout+m.stderr[-300:]
    except Exception as e: m=repr(e)[:80]
    s='=== %d P %.2f gain %.0f of %.0f nights %d | lat: %s\n%s'%(u,P,L[0]['gain'],L[0]['C0'],L[0]['nights'],'; '.join(sorted(set(re.findall(r'lat -?\d+',o)))),m); open('F:/Lopside/ztf/follow.txt','a',encoding='utf8').write(s+'\n'); done[u]=(F,m); pickle.dump(done,open(DN,'wb')); print(u,F,'%.0f s'%(time.time()-t0),flush=True)
