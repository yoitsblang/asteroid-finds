from lc import *
from scipy.stats import fisher_exact
import csv
o=np.load('jit.npy'); J={int(k):v for k,v in json.load(open('johnston.json')).items()}; n=o[:,0].astype(int); N,D,G,a=o[:,1],o[:,3],o[:,4],o[:,5]; c=o[:,2]/(N-7); belt=(a>1.7)&(a<4.2)&(D<40)&(D>2)
fl=np.array([LC[k]['bin'] if k in LC else '' for k in n]); kn=np.isin(n,list(J))|(fl=='B')|(fl=='M')|(fl=='?')
def per(k):
    try: return float(re.sub('[<>]','',LC[k]['P'])) if LC[k]['U'][:1] in('2','3') else np.nan
    except Exception: return np.nan
P=np.array([per(k) if k in LC else np.nan for k in n]); 
for dlo,dhi in ((2,5),(5,10),(10,20),(20,40)):
    s=belt&(G<18.5)&np.isfinite(P)&(D>=dlo)&(D<dhi); f=(P>2.1)&(P<4.); q=s&~kn&(c<1.3); j=s&~kn&(c>2.5); k=s&kn&(c>1.8); T=[[(j&f).sum(),(j&~f).sum()],[(q&f).sum(),(q&~f).sum()]]
    print('D %d-%d: spin 2.1-4 h: quiet %d of %d (%.0f%%) | jittery, on no list %d of %d (%.0f%%) | known doubles %d of %d | odds %.1f p %.1e | over 50 h: quiet %.0f%%, jittery %.0f%%'%(dlo,dhi,(q&f).sum(),q.sum(),100*f[q].mean(),(j&f).sum(),j.sum(),100*f[j].mean(),(k&f).sum(),k.sum(),*fisher_exact(T,'greater'),100*(P[q]>50).mean(),100*(P[j]>50).mean()))
j=belt&(G<17.2)&(c>4)&~kn; print('unlisted, G<17.2, jitter over 4:',j.sum())
for i in np.nonzero(j)[0][np.argsort(-c[j])]: print(n[i],'G %.1f D %.1f a %.2f N %d jitter %.1f agree %.2f rms %.2f km (%.2f D)'%(G[i],D[i],a[i],N[i],c[i],o[i,10]/o[i,11],o[i,14],o[i,14]/D[i]),LC.get(n[i],{}))
