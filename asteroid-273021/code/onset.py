"""When did 273021 get brighter? Step fitted to forced ZTF light. usage: onset.py"""
import csv,numpy as np,collections
R=[r for r in csv.DictReader(open('F:/AsteroidPairs/comet/img/ztfforce_273021.csv'))]
def ok(r):
    for t in r['near'].split():
        d,m=map(float,t.split('/'))
        if d<4 or (d<7 and m<19): return False
    return float(r['err'])<.9
def nights(Y):
    G=collections.defaultdict(list)
    for r in R:
        if ok(r) and Y(r['date']): G[(r['date'],r['band'])].append((float(r['ratio']),np.hypot(float(r['err']),.06*max(.5,float(r['ratio'])))))
    o={}
    for k,v in G.items(): x,e=np.array(v).T; w=1/e**2; m=(x*w).sum()/w.sum(); s=max(w.sum()**-.5,.06); o[k]=(m,s)
    return o
Q=nights(lambda d:d[:4] in ('2019','2022')); base={}
for b in 'gri':
    v=np.array([x for k,x in Q.items() if k[1]==b])
    if len(v)>2: w=1/(v[:,1]**2+.15**2); base[b]=((v[:,0]*w).sum()/w.sum(),max(w.sum()**-.5,np.std(v[:,0])/len(v)**.5),len(v),np.std(v[:,0]))
print('quiet level (light / expected V light):',{b:tuple(round(float(x),3) for x in v) for b,v in base.items()})
N=nights(lambda d:d[:4]=='2024'); P=collections.defaultdict(list)
for (d,b),(m,s) in N.items():
    if b in base: P[d].append((m/base[b][0],s/base[b][0]))
D=sorted(P); T=np.array([(np.datetime64(d)-np.datetime64('2024-08-01'))/np.timedelta64(1,'D') for d in D]); X=[]
for d in D: x,e=np.array(P[d]).T; w=1/e**2; X.append(((x*w).sum()/w.sum(),np.hypot(w.sum()**-.5,.12)))
X=np.array(X)
for d,t,(m,s) in zip(D,T,X): print(d,'%.2f +- %.2f'%(m,s),'#'*int(max(0,m)*20))
def fit(t0,ramp=0,free=True):
    k=T<45; f=np.clip((T[k]-t0)/max(ramp,1e-6),0,1); w=1/X[k,1]**2; y=X[k,0]; A=np.stack([np.ones(k.sum()),f],1); 
    if not free: c=np.array([1,((y-1)*f*w).sum()/max((f*f*w).sum(),1e-9)])
    else: c=np.linalg.lstsq(A*np.sqrt(w)[:,None],y*np.sqrt(w),rcond=None)[0]
    return ((y-A@c)**2*w).sum(),c,k.sum()
for free in (True,False):
    B=min((fit(t,r,free)[0],t,r) for t in np.arange(-40,30,.5) for r in (0,2,5,10,15)); c=fit(B[1],B[2],free); L=[t for t in np.arange(-40,30,.5) if min(fit(t,r,free)[0] for r in (0,2,5,10,15))<B[0]+4]; flat=fit(200,0,free)
    print('before level','free' if free else 'fixed to 1','| start',np.datetime64('2024-08-01')+int(np.floor(B[1])),'ramp',B[2],'d | range',np.datetime64('2024-08-01')+int(np.floor(L[0])),'to',np.datetime64('2024-08-01')+int(np.floor(L[-1])),'| chi2 %.1f for %d nights, flat %.1f'%(B[0],c[2],flat[0]),'| before %.2f, after %.2f'%(c[1][0],c[1].sum()))
