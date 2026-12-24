from search import *
o=np.load('jit.npy'); J={int(k):v for k,v in json.load(open('johnston.json')).items()}; n=o[:,0].astype(int); N,D,G,a=o[:,1],o[:,3],o[:,4],o[:,5]; c=o[:,2]/(N-7); coh=o[:,10]/np.maximum(o[:,11],1e-9); kn=np.isin(n,list(J)); y0=np.array([J[k][0] if k in J else 0 for k in n]); belt=(a>1.7)&(a<4.2)
print('known pairs in the sample',(kn&belt).sum())
from scipy.stats import chi2
for lo,hi in ((8,15),(15,16),(16,17),(17,18),(18,19),(19,20),(20,21.5)):
    w=belt&(G>=lo)&(G<hi)&(D<40); q=[0,1.3,1.8,2.5,4,99]; print('G %d-%d: %6d (known %3d) |'%(lo,hi,w.sum(),(w&kn).sum()),' | '.join('%.1f-%.1f: %d of %d = %.1f%%'%(x,y,(w&kn&(c>=x)&(c<y)).sum(),(w&(c>=x)&(c<y)).sum(),100*(w&kn&(c>=x)&(c<y)).sum()/max(1,(w&(c>=x)&(c<y)).sum())) for x,y in zip(q[:-1],q[1:])))
w=belt&(G<18)&(D<40)
print('G<18, D<40: median jitter known %.2f, others %.2f'%(np.median(c[w&kn]),np.median(c[w&~kn])))
for y in (2020,2025,2026):
    x=w&(y0>=y); print('announced since',y,x.sum(),'median',np.round(np.median(c[x]),2),'over 1.8:',(c[x]>1.8).sum(),'over 2.5:',(c[x]>2.5).sum(),'| all others over 1.8: %.1f%%, over 2.5: %.1f%%'%(100*(c[w&~kn]>1.8).mean(),100*(c[w&~kn]>2.5).mean()))
for nm,x in (('known',w&kn&(c>1.8)),('others',w&~kn&(c>1.8)),('quiet',w&(c<1.3))): print(nm,x.sum(),'agreement of neighbour passages median %.2f, quartiles'%np.median(coh[x]),np.round(np.percentile(coh[x],[10,25,75]),2),'rms km / D median %.2f'%np.median(o[x,14]/D[x]))
