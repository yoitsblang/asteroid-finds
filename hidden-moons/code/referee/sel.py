import json,csv,sys,numpy as np; sys.path.insert(0,'F:/Moons'); import os; os.chdir('F:/Moons')
from lc import LC
import re
o=np.load('jit.npy'); J={int(k) for k in json.load(open('johnston.json'))}; n=o[:,0].astype(int); N,D,G,a=o[:,1],o[:,3],o[:,4],o[:,5]; c=o[:,2]/(N-7); belt=(a>1.7)&(a<4.2)
sp={int(r[0]):(abs(float(r[1])),float(r[5]) if r[5] else np.nan) for r in list(csv.reader(open('F:/Yark/dr4spin.csv')))[1:]}
def per(k):
    try: return float(re.sub('[<>]','',LC[k]['P'])) if LC[k]['U'][:1] in('2','3') else np.nan
    except Exception: return np.nan
Pl=np.array([per(k) if k in LC else np.nan for k in n]); Pg=np.array([sp.get(k,(np.nan,))[0] for k in n]); fl=np.array([LC[k]['bin'] if k in LC else '' for k in n]); kn=np.isin(n,list(J))|(fl=='B')|(fl=='M')|(fl=='?')
w0=belt&(D>2)&(D<20)&(G<17.5)
for nm,P in (('LCDB',Pl),('DR4 spin',Pg)):
    for lab,ex in (('all',np.ones(len(n),bool)),('known and flagged doubles removed',~kn)):
        f=w0&ex&(P>2.1)&(P<4); s=w0&ex&(P>5)&(P<30); m=w0&ex&(P>4)&(P<5); print(nm,lab,'fast %d of %d = %.0f%% over 1.8, %.0f%% over 2.5 | 4-5 h %d of %d | slow %d of %d = %.0f%% , %.1f%% over 2.5'%((c[f]>1.8).sum(),f.sum(),100*(c[f]>1.8).mean(),100*(c[f]>2.5).mean(),(c[m]>1.8).sum(),m.sum(),(c[s]>1.8).sum(),s.sum(),100*(c[s]>1.8).mean(),100*(c[s]>2.5).mean()))
f=w0&(Pl>2.1)&(Pl<4)
for lo,hi in ((2,4),(4,7),(7,12),(12,20)): x=f&(D>=lo)&(D<hi); print('fast, D %d-%d: %d of %d over 1.8; known doubles %d'%(lo,hi,(c[x]>1.8).sum(),x.sum(),(x&kn).sum()))
print('all with G<17.5 D 2-20 without any known spin: over 1.8 %.1f%% of %d; with LCDB spin: %.1f%% of %d'%(100*(c[w0&~np.isfinite(Pl)]>1.8).mean(),(w0&~np.isfinite(Pl)).sum(),100*(c[w0&np.isfinite(Pl)]>1.8).mean(),(w0&np.isfinite(Pl)).sum()))
# mixture with bootstrap of all three numbers
rng=np.random.default_rng(0); ok=belt&(D>2)&(D<20)&np.isfinite(Pl); fa=(Pl>2.1)&(Pl<4); kd=np.nonzero(ok&kn&(c>1.8)&(G<18.5))[0]; kd2=np.nonzero(ok&np.isin(n,list(J))&(c>1.8)&(G<18.5))[0]; print('fast share of doubles: with flagged %.2f (%d), Johnston only %.2f (%d); of these jitter over 2.5 %.2f'%(fa[kd].mean(),len(kd),fa[kd2].mean(),len(kd2),fa[kd][c[kd]>2.5].mean()))
for lo,hi in ((14,17),(17,18),(18,19)):
    q=np.nonzero(ok&~kn&(G>=lo)&(G<hi)&(c<1.2))[0]; j=np.nonzero(ok&~kn&(G>=lo)&(G<hi)&(c>2.5))[0]; b=[]
    for _ in range(3000): x,y,z=(fa[rng.choice(i,len(i))].mean() for i in (j,q,kd)); b.append((x-y)/(z-y))
    x,y=fa[j].mean(),fa[q].mean(); print('G %d-%d jitter over 2.5 unlisted n=%d fast %.2f quiet %.2f | mixture if doubles are 84%% fast: %.0f%% (68%%: %.0f-%.0f) ; if 60%% fast %.0f%% ; if 100%% fast %.0f%%'%(lo,hi,len(j),x,y,100*(x-y)/(fa[kd].mean()-y),100*np.percentile(b,16),100*np.percentile(b,84),100*(x-y)/(.6-y),100*(x-y)/(1-y)))
# Gaia list
L=list(csv.reader(open('lit/dr4phys.csv'))); print(L[0]); 
