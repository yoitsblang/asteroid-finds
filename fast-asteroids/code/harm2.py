"""Three or four bumps test for any (n,f). usage: harm2.py left|likely -> prints verdict per asteroid"""
import sys; sys.path.insert(0,'F:/AsteroidPairs/tess'); from spin import *; import pickle,glob,csv,re,collections
from scipy.ndimage import median_filter
FR=[(1,4),(1,3),(1,2),(2,3),(3,4),(5,4),(4,3),(3,2),(5,3),(2,1)]
def test(n,f0,zmin=12):
    out=[]
    for g in sorted(glob.glob(f'lc/{n}_*.pkl')):
        L=pickle.load(open(g,'rb'))
        if L is None: continue
        t,y,w,m=clean(L)
        if len(t)<150: continue
        T=t[-1]-t[0]; ny=.5/np.median(np.diff(t))
        if f0>ny-1: continue
        fr,p=scan(t,y,w,1.5,min(2.05*f0,200)); q=max(101,int(4/(fr[1]-fr[0]))|1); Z=p*np.log(2)/np.maximum(median_filter(p,q,mode='nearest'),1e-9); o=abs(fr-f0)<max(1.2/T,.003*f0); k=np.nonzero(o)[0][Z[o].argmax()]
        r={}
        for a,b in FR: x=abs(fr-fr[k]*a/b)<.6/T; r[(a,b)]=float(Z[x].max()) if x.any() else np.nan
        hi=fr>4; kb=np.nonzero(hi)[0][Z[hi].argmax()]; out.append(dict(n=n,s=int(re.findall(r'\d+',g.split('\\')[-1])[1]),T=T,f=fr[k],z=Z[k],fb=fr[kb],zb=Z[kb],r=r,V=float(np.nanmedian(L['V']))))
    return out
def verdict(o):
    o=[x for x in o if x['z']>=12 or x['zb']>=15]
    if not o: return 'no answer'
    b=lambda ks:max(np.nan_to_num(x['r'][k]) for x in o for k in ks); m=max(x['z'] for x in o)
    if b([(1,3),(2,3),(4,3),(5,3)])>=12: return 'three bumps'
    if b([(1,4),(3,4),(5,4)])>=12: return 'four bumps'
    if m<12: return 'another wave'
    h=max(o,key=lambda x:x['z']); 
    if h['r'][(1,2)]>h['z']: return 'half wave stronger'
    if any(abs(x['fb']-x['f'])<2/x['T'] and x['zb']>=15 for x in o): return 'CONFIRMED'
    return 'seen, weak'
if __name__=='__main__':
    if sys.argv[1]=='left': K=[(int(c['n']),float(c['ff'])) for c in pickle.load(open('left_list.pkl','rb'))]
    else: K=[(int(r['number']),float(r['brightness_waves_per_day'])) for r in csv.DictReader(open('C:/Users/HP-Omen/Documents/Sky Hunt/release/fast-asteroids/fast_spinners.csv',encoding='utf8')) if (r['grade']=='secure')==(sys.argv[1]=='secure')]
    have={int(re.findall(r'\d+',g.split('\\')[-1])[0]) for g in glob.glob('lc/*.pkl')}; R={}
    for n,f in K:
        if n not in have: continue
        o=test(n,f)
        if not o: continue
        v=verdict(o); R[n]=(f,v,o); x=max(o,key=lambda x:x['z']); print('%-7d %.3f/d 48/f %.4f h | %-18s | z %.1f (s%d V%.1f) best %.3f z %.1f | '%(n,f,48/f,v,x['z'],x['s'],x['V'],x['fb'],x['zb'])+' '.join('%d/%d:%.0f'%(k+(x['r'][k],)) for k in FR if x['r'][k]>=8),flush=True)
    pickle.dump(R,open(f'harm_{sys.argv[1]}.pkl','wb')); print('DONE',collections.Counter(v[1] for v in R.values()))
