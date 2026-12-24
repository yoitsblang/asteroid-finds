from com import *
Z=np.load('../S.npy'); print(Z.shape,'with D',np.isfinite(Z[:,13]).sum())
A=np.load('../rows/a0.npy'); ua=set(np.unique(A[:,0]).astype(int)); print('a0 asteroids',len(ua)); B=np.load('../rows/b0.npy'); ub=set(np.unique(B[:,0]).astype(int)); print('b0',len(ub),'overlap',len(ua&ub))
ina=np.array([int(z) in ua for z in Z[:,0]]); b=np.isfinite(Z[:,13])&(Z[:,12]<4)&(Z[:,13]<1200)
for nm,w in (('a0 file, a<4, D',b&ina),('D>=20 all',b&(Z[:,13]>=20)),('D 12-20',b&(Z[:,13]<20)),('all',b),('D>=20 Trojans too',np.isfinite(Z[:,13])&(Z[:,13]>=20))): print(nm,w.sum(),'S>0 %.4f'%(Z[w,1]>0).mean(),'S>3sig',((Z[:,1]/Z[:,2])[w]>3).sum())
w=b&ina; print('D range in a0',Z[w,13].min(),np.percentile(Z[w,13],[1,50,99]))
csvr=list(csv.DictReader(open('../pub/sizes_from_light.csv')));L=np.array([float(r['diameter_from_light_km']) for r in csvr]);T=np.array([float(r['listed_diameter_km']) for r in csvr]);E=np.array([float(r['error_from_light_km']) for r in csvr]);dm=np.array([float(r['disc_mas']) for r in csvr])
print('csv rows',len(L),'neg',(L<0).sum(),'neg T>20',((L<0)&(T>20)).sum(),(T>20).sum(),'err/size median',np.median(E/T),'share err<20%',(E/T<.2).mean(),'<30%',(E/T<.3).mean(),'>50%',(E/T>.5).mean())
print('biggest ratio'); i=np.argsort(-L/T)[:12]; [print(csvr[j]['number'],T[j],L[j],E[j],dm[j],csvr[j]['note']) for j in i]
print('pull >3.5',sum(float(r['pull_errors'])>3.5 for r in csvr),'<-3.5',sum(float(r['pull_errors'])<-3.5 for r in csvr)); 
import re
pu=np.array([float(r['pull_errors']) for r in csvr]); no=np.array([r['note'] for r in csvr]); aa=np.array([float(r['a_au']) for r in csvr]); w=(dm<60)&(aa<3.6); print('belt narrow',w.sum(),'low',(pu[w]<-3.5).sum(),'high',(pu[w]>3.5).sum(),'below zero among low',((pu<-3.5)&w&(L<0)).sum(),'of low flagged jitter>2.5',((pu<-3.5)&w&np.array(['jitter' in x for x in no])).sum())
print(collections.Counter(no))
jit=np.array([float(r['jitter'] or np.nan) for r in csvr]); lo=w&(pu<-3.5); print('jit of low',np.round(np.sort(jit[lo]),2)); print('jit all >1.8',(jit[w]>1.8).mean(),'>1.3',(jit[w]>1.3).mean()); print('low with jit>1.3',(jit[lo]>1.3).sum(),'>1.8',(jit[lo]>1.8).sum(),'of',lo.sum())
