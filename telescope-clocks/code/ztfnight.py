from clockfit2 import *
w=(st==code('I41'))&(yr>2020.9)&(yr<2021.12); d=D[w]; nt=np.floor(d[:,1]+0.0).astype(int); import datetime as dt
for m in np.unique(nt):
    q=d[nt==m]
    if len(q)<150: continue
    r=q[:,4:6]-np.median(q[:,4:6],0); v=q[:,6:8]; # one night: constant + clock x speed
    k=(abs(r)<900).all(1); r=r[k]; v=v[k]; X=np.concatenate([v[:,0]-v[:,0].mean(),v[:,1]-v[:,1].mean()]); Y=np.concatenate([r[:,0]-r[:,0].mean(),r[:,1]-r[:,1].mean()]); c=-(X@Y)/(X@X); e=np.std(Y+c*X)/np.sqrt(X@X)
    print((dt.date(2000,1,1)+dt.timedelta(days=int(m)+0)).isoformat(),len(q),'%+.1f +- %.1f'%(c,e))
