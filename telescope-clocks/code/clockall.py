"""All stations, year by year."""
import sys; from clockfit2 import *
y0=np.floor(yr).astype(int); key=st*100000+y0; u,c=np.unique(key,return_counts=True); print(len(np.unique(st)),'stations,',(c>=200).sum(),'station-years with 200 or more nights',flush=True)
o=np.argsort(key,kind='stable'); ks=key[o]; b=np.searchsorted(ks,u); e_=np.append(b[1:],len(ks)); out=[]
nm=lambda s:chr(s//65536)+chr(s//256%256)+chr(s%256)
for k,i,j in zip(u,b,e_):
    if j-i<200: continue
    q=o[i:j]
    if len(q)>400000: q=q[np.random.default_rng(0).choice(len(q),400000,False)]
    d=D[q]
    try:
        n,v,e,s=fit(d); h=[]
        for p in (0,1): _,w,f,_=fit(d[d[:,2].astype(int)%2==p]); h+=[w[0,0],f[0,0]]
    except Exception as x: continue
    out.append([k//100000,k%100000,n,v[0,0],e[0,0],v[1,0],e[1,0],v[2,0],e[2,0],*h,v[0,1],e[0,1],s[0],s[1]])
O=np.array(out); np.save('clock/all.npy',O)
