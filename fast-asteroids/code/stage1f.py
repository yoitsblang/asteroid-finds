"""Stage 1 of the written rules on finished chunks: fast peak at least 10 above the best slow one and at least 8 above the highest of 10 shuffled copies. usage: stage1.py real|fake -> s1_<mode>.pkl"""
import sys,glob,pickle; sys.path.insert(0,'F:/AsteroidPairs/fast'); from confirm import *
mode=sys.argv[1]; f=F_+f's1_{mode}.pkl'; D_=pickle.load(open(f,'rb')) if os.path.exists(f) else {}; R=np.concatenate([np.load(q) for q in sorted(glob.glob(OUT+f'{mode}_*.npy'))]); print(mode,'searched',len(R))
# a cheap floor first: S cannot beat shuffles+8 if it is below the typical shuffled maximum for its number of seasons
flo=lambda sea: 14+1.45*sea
c=R[(R['Sf']-R['Ss']>=10)&(R['Sf']>flo(R['sea']))]; print('fast peak 10 above slow:',int((R['Sf']-R['Ss']>=10).sum()),'worth shuffling:',len(c),flush=True)
for r in c:
    n=int(r['n'])
    if n in D_: continue
    a,z=ground(n); g=one(*z[:4],np.random.default_rng(n) if mode.startswith('fake') else None); f0,df,S=run_scan(g,1.,FM,over=3.); rr=np.random.default_rng(n+1); t,y,so,ws,ns,sea=g; mx=[]
    for _ in range(10):
        yy=y.copy()
        for j in range(ns): yy[so[j]:so[j+1]]=rr.permutation(yy[so[j]:so[j+1]])
        mx.append(float(run_scan((t,yy)+g[2:],1.,FM,over=3.)[2].max()))
    D_[n]=dict(n=n,f=float(r['ff']),P=48/float(r['ff']),S=float(r['Sf']),slow=float(r['Ss']),fs=float(r['fs']),second=float(r['Sf2']),f2=float(r['ff2']),noise=max(mx),mn=float(np.mean(mx)),pts=int(r['pts']),sea=int(r['sea']),span=float(r['span']),H=float(r['H']),a=float(r['a']),sc=float(r['sc']),ok=bool(r['Sf']>=max(mx)+8))
    if len(D_)%50==0: pickle.dump(D_,open(f,'wb')); print(len(D_),sum(d['ok'] for d in D_.values()),flush=True)
pickle.dump(D_,open(f,'wb')); g=sorted([d for d in D_.values() if d['ok']],key=lambda d:d['noise']-d['S']); print(mode,'stage 1 passes',len(g)); print('noise max vs seasons',[(s,round(float(np.mean([d['noise'] for d in D_.values() if d['sea']==s])),1),round(float(flo(s)),1)) for s in range(2,16,2) if any(d['sea']==s for d in D_.values())])
for d in g[:60]: print('%7d P %.4f h (f %.4f) S %.0f noise %.0f slow %.0f (%.3f h) second %.0f (f %.3f) pts %d sea %d H %.2f a %.2f'%(d['n'],d['P'],d['f'],d['S'],d['noise'],d['slow'],48/d['fs'],d['second'],d['f2'],d['pts'],d['sea'],d['H'],d['a']))
