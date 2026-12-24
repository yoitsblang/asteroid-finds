import sys; from clockfit2 import *
s=sys.argv[1]; y0=float(sys.argv[2]); mm=int(sys.argv[3]); w=(st==code(s))&(yr>=y0); d=D[w]; y=yr[w]; mon=np.floor((y-1990)*12).astype(int)
print(s)
for m in np.unique(mon):
    q=d[mon==m]
    if len(q)<mm: continue
    n,v,e,_=fit(q); print('%d-%02d n %6d clock %+6.2f +- %.2f  RA %+6.2f+-%.2f  Dec %+6.2f+-%.2f'%(1990+m//12,m%12+1,n,v[0,0],e[0,0],v[1,0],e[1,0],v[2,0],e[2,0]))
