import csv,json,numpy as np
R={int(r[0]):r for r in list(csv.reader(open('dr4spin.csv')))[1:]}; J=json.load(open('bft.json')); D,C=J['d'],J['cols']; la,te=C.index('spins.lat.value'),C.index('spins.technique'); from collections import Counter
rows=[]; src=Counter()
for k,v in D.items():
    n=int(k)
    if n not in R or not v[la]: continue
    t=v[te]; t=t if isinstance(t,list) else [t]; L=[(a,b) for a,b in zip(v[la],t) if a is not None]
    q=[a for a,b in L if b and b.startswith('LCI')]; src.update(b for _,b in L)
    if q and (np.sign(q)==np.sign(q[0])).all(): rows.append((n,np.sign(q[0]),np.sign(float(R[n][1])),float(R[n][5]) if R[n][5] else np.nan,min(abs(np.array(q))),float(R[n][11]),float(R[n][3])))
A=np.array(rows); print(len(A),'with an inversion model (LCI) on one side and a Gaia axis',src.most_common(6)); ag=A[:,1]==A[:,2]
for l,h in ((0,.55),(.55,.7),(.7,.85),(.85,1.01)):
    q=(A[:,3]>=l)&(A[:,3]<h)&(A[:,4]>20); p=ag[q].mean(); e=np.sqrt(p*(1-p)/q.sum()); print('b/a %.2f-%.2f: same sense %.1f +- %.1f%% of %d -> strength factor %.2f'%(l,h,100*p,100*e,q.sum(),2*p-1))
for l,h in ((0,30),(30,45),(45,60),(60,90),(90,400)): q=(A[:,5]>=l)&(A[:,5]<h); print('Gaia light points %d-%d: %.1f%% of %d'%(l,h,100*ag[q].mean(),q.sum()))
