"""When did the ZTF clock change? Month by month, then day by day."""
from clockfit2 import *
w=(st==code('I41')); d=D[w]; y=yr[w]; mon=np.floor((y-2017)*12).astype(int)
for m in np.unique(mon):
    q=d[mon==m]
    if len(q)<800: continue
    n,v,e,s=fit(q); print('%d-%02d n %6d clock %+7.2f +- %.2f  RA %+7.2f  Dec %+7.2f'%(2017+m//12,m%12+1,n,v[0,0],e[0,0],v[1,0],v[2,0]))
