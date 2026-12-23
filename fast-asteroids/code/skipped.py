"""harm2.py skips sectors whose pictures are too far apart to show the fast wave itself. Those sectors can still show a slower wave (1/4, 1/3, 1/2, 2/3, 3/4 of it), which would mean more bumps per turn. Same limit: 12."""
from harm2 import *
C=[]
for nm in ('secure','likely','left'):
    if nm=='left': K=[(int(c['n']),float(c['ff'])) for c in pickle.load(open('left_list.pkl','rb'))]
    else: K=[(int(r['number']),float(r['brightness_waves_per_day'])) for r in csv.DictReader(open('C:/Users/HP-Omen/Documents/Sky Hunt/release/fast-asteroids/fast_spinners.csv',encoding='utf8')) if (r['grade']=='secure')==(nm=='secure')]
    V=pickle.load(open(f'harm_{nm}.pkl','rb'))
    for n,f0 in K:
        for g in sorted(glob.glob(f'lc/{n}_*.pkl')):
            L=pickle.load(open(g,'rb'))
            if L is None: continue
            t,y,w,m=clean(L)
            if len(t)<150: continue
            T=t[-1]-t[0]; ny=.5/np.median(np.diff(t))
            if f0<=ny-1: continue
            best=max([x for x in V[n][2]],key=lambda x:x['z'])['f'] if n in V else f0
            fr,p=scan(t,y,w,1.5,ny-.2); q=max(101,int(4/(fr[1]-fr[0]))|1); Z=p*np.log(2)/np.maximum(median_filter(p,q,mode='nearest'),1e-9); r={}
            for a,b in [(1,4),(1,3),(1,2),(2,3),(3,4)]:
                x=abs(fr-best*a/b)<.6/T; r[f'{a}/{b}']=float(Z[x].max()) if x.any() else 0
            k=np.nonzero(fr>4)[0][Z[fr>4].argmax()]; C.append((nm,n,f0,max(r.values())))
            if max(r.values())>=9: print(nm,n,'%.3f'%f0,V[n][1] if n in V else '-',g.split('_')[-1],'ny %.0f'%ny,' '.join('%s:%.1f'%i for i in r.items() if i[1]>=6),'| best %.3f z %.1f'%(fr[k],Z[k]),flush=True)
print('sectors',len(C),'asteroids',len({c[1] for c in C}))
