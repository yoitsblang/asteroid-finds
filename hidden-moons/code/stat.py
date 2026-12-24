from search import *
import os
out=[]; ff=sorted(glob.glob('rows/*.npy'))
for f in ff:
    try: R=np.load(f)
    except Exception: continue
    n=R[:,0].astype(int); b=np.nonzero(np.r_[True,n[1:]!=n[:-1]])[0]; e=np.r_[b[1:],len(R)]
    for i,j in zip(b,e):
        if j-i<20: continue
        r=R[i:j]; D=dia(int(r[0,0])); Q,y,V,s=base(r,D); out.append((r[0,0],j-i,(y**2).sum(),D,r[0,17],r[0,18],np.median(s),np.median(r[:,4]),abs(y).max()))
o=np.array(out); np.save('stat.npy',o); c=o[:,2]/(o[:,1]-7); print(len(ff),'files',len(o),'asteroids; chi2/dof quantiles 5 25 50 75 95 99 99.5 99.9:',np.round(np.percentile(c,[5,25,50,75,95,99,99.5,99.9]),2))
for x,y in ((8,14),(14,16),(16,17),(17,18),(18,19),(19,20),(20,22)):
    w=(o[:,4]>=x)&(o[:,4]<y)
    if w.sum()>20: print('G %d-%d %6d median %.2f, 99%% %.2f, over 2.5: %d, over 4: %d, drop possible >60: %d'%(x,y,w.sum(),np.median(c[w]),np.percentile(c[w],99),(c[w]>2.5).sum(),(c[w]>4).sum(),((o[w,2]-(o[w,1]-7))>50).sum()))
