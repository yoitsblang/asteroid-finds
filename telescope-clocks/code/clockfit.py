import numpy as np,json,csv
D=np.load('clock/rows.npy'); nm=lambda x:chr(int(x)//65536)+chr(int(x)//256%256)+chr(int(x)%256)
G=D[:,0].astype(np.int64); o=np.argsort(G,kind='stable'); D=D[o]; G=G[o]; g,i=np.unique(G,return_index=True); j=np.r_[i[1:],len(G)]; rng=np.random.default_rng(1); R=[]
def fit(d,use=(0,1),W=None):
    A=np.zeros((3,3)); B=np.zeros(3)
    for k in use:
        r=d[:,4+k]; x=d[:,6+k]; w=W[k]; A[k,k]+=w.sum(); A[k,2]+=(w*x).sum(); A[2,k]+=(w*x).sum(); A[2,2]+=(w*x*x).sum(); B[k]+=(w*r).sum(); B[2]+=(w*x*r).sum()
    ix=list(use)+[2]; return np.linalg.solve(A[np.ix_(ix,ix)],B[ix])[-1]
for q,a,b in zip(g,i,j):
    if b-a<300: continue
    d=D[a:b]; 
    for it in range(2): m=np.median(d[:,4:6],0); s=np.percentile(abs(d[:,4:6]-m),68,axis=0); d=d[(abs(d[:,4:6]-m)<3.5*s).all(1)]
    v=[np.full(len(d),1/s[k]**2) for k in (0,1)]; B=10; grp=(d[:,2].astype(int)*7919)%B; f=[]
    try:
        x=fit(d,(0,1),v); xr=fit(d,(0,),v); xd=fit(d,(1,),v)
        for z in range(B): w=grp!=z; f.append([fit(d[w],u,[y[w] for y in v]) for u in ((0,1),(0,),(1,))])
    except np.linalg.LinAlgError: continue
    f=np.array(f); e=np.sqrt((B-1)/B*((f-f.mean(0))**2).sum(0)); R.append((q,len(d),*s,-x,e[0],-xr,e[1],-xd,e[2]))   # minus: clock late (+) = reported time after the true one
R=np.array(R); np.save('clock/fit.npy',R); print(len(R),'telescope-catalogue-years'); z=(R[:,6]-R[:,8])/np.hypot(R[:,7],R[:,9]); w=R[:,5]<.3
print('RA against Dec: scatter %.2f errors, median diff %.2f (all); error under 0.3 s: %d, scatter %.2f'%(np.percentile(abs(z),68),np.median(z),w.sum(),np.percentile(abs(z[w]),68)))
for r in R[np.argsort(-R[:,1])][:60]: q=int(r[0]); k=q//32; print(nm(k//256),chr(k%256),1994+2*(q%32),'n %7d scatter %3.0f | clock %+.3f +- %.3f s | from RA %+.3f +- %.3f  from Dec %+.3f +- %.3f'%(r[1],r[2],r[4],r[5],r[6],r[7],r[8],r[9]))
