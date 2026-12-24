import json; from clockfit2 import *
R={}
for s,y0,mm in (('I41',2017.5,700),('P07',2020,1500),('327',2024.9,700),('T05',2017.5,3000)):
    w=(st==code(s))&(yr>=y0); d=D[w]; mon=np.floor((yr[w]-1990)*12).astype(int); R[s]=[]
    for m in np.unique(mon):
        q=d[mon==m]
        if len(q)<mm: continue
        if len(q)>40000: q=q[np.random.default_rng(1).choice(len(q),40000,False)]
        n,v,e,_=fit(q); R[s].append([1990+(m+.5)/12,v[0,0],e[0,0],n])
json.dump(R,open('clock/monthly.json','w'))
