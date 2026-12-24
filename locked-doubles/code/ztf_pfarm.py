"""axis-free test with all telescopes for a list of hits. pfarm.py PART OF MODE MAXSEC (MODE 1 with Gaia, 0 frozen forecast)"""
import sys,json,os,subprocess as sp,time
P,Q,MO,MX=int(sys.argv[1]),int(sys.argv[2]),sys.argv[3],float(sys.argv[4]); t0=time.time(); O=json.load(open('F:/Lopside/sumfollow.json')); D=json.load(open('F:/Lopside/dist.json'))
G=[o for o in O if o['apart']<o['one']-40 and o['apart']<o['touch']-25 and o['apart']<1.8*o['n'] and o['u'] not in (9557,1722,1365)]; G.sort(key=lambda o:-(min(o['one'],o['touch'])-o['apart'])/o['n']**.5)
if len(sys.argv)>5: G=[o for o in O if o['u'] in [int(x) for x in sys.argv[5].split(',')]]
for i,o in enumerate(G):
    if i%Q!=P or time.time()-t0>MX: continue
    u=o['u']; f=f'pf_{u}_{MO}.txt'
    if os.path.exists(f) and 'apart' in open(f).read(): continue
    if not os.path.exists(f'multi_{u}_touch.pkl'): print(u,'no multi'); continue
    r=sp.run([sys.executable,'-X','utf8','-W','ignore','polefree.py',str(u),MO,'touch,'+','.join(D[str(u)])],capture_output=True,text=True,env=dict(os.environ,OMP_NUM_THREADS='1'),timeout=1800)
    open(f,'w').write(r.stdout+('' if r.returncode==0 else r.stderr[-600:])); print(u,'%.0f s'%(time.time()-t0),r.returncode,flush=True)
