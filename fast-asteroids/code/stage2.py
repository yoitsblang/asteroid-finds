"""Stage 2: does an independent data set show the same fast spin? Gaia alone, and every ground survey alone. usage: stage2.py real|fake -> s2_<mode>.pkl"""
import sys,pickle; sys.path.insert(0,'F:/AsteroidPairs/fast'); from confirm import *
mode=sys.argv[1]; D_=pickle.load(open(F_+f's1_{mode}.pkl','rb')); A=gaia_all(); N=A['n']; f2=F_+f's2_{mode}.pkl'; O=pickle.load(open(f2,'rb')) if os.path.exists(f2) else {}
for d in sorted((d for d in D_.values() if d['ok']),key=lambda d:d['noise']-d['S']):
    n=d['n']
    if n in O: continue
    hw=max(.004,1.5/max(d['span'],20)); a,z=ground(n); m=z[1]
    if mode=='fake':
        g=prep(*z[:4],maxspan=160.); rr=np.random.default_rng(n); y=g[1].copy()
        for j in range(g[4]): y[g[2][j]:g[2][j+1]]=rr.permutation(y[g[2][j]:g[2][j+1]])
    s=survey_test(*z[:4],d['f'],hw); i=np.searchsorted(N,[n,n+1]); b=A[i[0]:i[1]]; q=gaia_test(*gaia_series(b),d['f'],min(hw,.006)) if len(b)>=12 else None
    good=[k for k,v in s.items() if v['p']<=.001]; O[n]=dict(d,survey=s,gaia=q,ng=len(b),good=good,conf=bool((q and q['p']<=.001) or len(good)>=2)); pickle.dump(O,open(f2,'wb'))
c=[o for o in O.values() if o['conf']]; print(mode,'stage 1',len(O),'confirmed by independent data',len(c))
for o in sorted(O.values(),key=lambda o:(not o['conf'],o['noise']-o['S'])):
    print('%7d %s P %.5f h f %.4f S %.0f/noise %.0f/slow %.0f (%.2f h) H %.2f a %.2f pts %d | Gaia %s | %s'%(o['n'],'YES' if o['conf'] else ' - ',o['P'],o['f'],o['S'],o['noise'],o['slow'],48/o['fs'],o['H'],o['a'],o['pts'],'p %.3f S %.0f (n %d)'%(o['gaia']['p'],o['gaia']['S'],o['gaia']['n']) if o['gaia'] else 'n %d'%o['ng'],' '.join('%s p %.4f rank %d'%(k,v['p'],v['rank']) for k,v in o['survey'].items())))
