import numpy as np,json,glob,csv,time
t0=time.time()
S0={int(k):v for k,v in json.load(open('sizes.json'))['d'].items()}
print(list(S0.items())[:3])
Z=np.load('S.npy'); Zd={int(z[0]):z for z in Z}
R=np.concatenate([np.load(f) for f in glob.glob('rows/[ab]*.npy')]); n=R[:,0].astype(int); o=np.argsort(n,kind='stable'); R,n=R[o],n[o]; u,s=np.unique(n,return_index=True); e=np.r_[s[1:],len(R)]
print(R.shape,len(u),time.time()-t0)
def nm(D): return (1.18,.43,.0249,.196) if D<30 else (1.12,.24,.0243,.156) if D<60 else (1.48,1.06,.0107,.335)
out=[]
W=110.
for k,i,j in zip(u,s,e):
    z=Zd.get(int(k)); 
    if z is None or not np.isfinite(z[13]): continue
    D=z[13]; r=R[i:j]
    th=D*r[:,4]; r=r[(th<60)&(r[:,16]>0)]
    if len(r)<14: continue
    p=nm(D); v=p[0]**2*r[:,2]+p[1]**2*r[:,3]+(p[2]*D*r[:,4])**2+p[3]**2; h=1/(1+(D*r[:,4]/W)**2)
    A=np.c_[r[:,8:14],r[:,14]*h,r[:,15]*h]; y=r[:,7]-0.03; w=1/np.sqrt(v); 
    res=[]
    def sol(cols,ok,y):
        M=A[ok][:,cols]*w[ok,None]; c=np.sqrt((M**2).sum(0)); q,rr=np.linalg.qr(M/c); x=np.linalg.solve(rr,q.T@(y[ok]*w[ok]))/c; C=np.linalg.inv(rr)@np.linalg.inv(rr).T/np.outer(c,c); return x,C
    ok=np.ones(len(r),bool); c7=list(range(7))
    for it in range(5):
        x,C=sol(c7,ok,y); ee=(y-A[:,:7]@x)*w; ok2=abs(ee)<4.5*max(1,1.4826*np.median(abs(ee)))
        if (ok2==ok).all() or ok2.sum()<12: break
        ok=ok2
    f2=(ee[ok]**2).sum()/(ok.sum()-7); 
    x0,C0=sol(c7,ok,y+0.03)          # no constant
    x8,C8=sol(list(range(8)),ok,y+0.03)
    out.append([k,x[6],np.sqrt(C[6,6]*max(1,f2)),x0[6],x8[6],np.sqrt(C8[7,7]*max(1,f2)),x8[7],ok.sum(),f2,(th.mean()),np.degrees(r[:,5]).mean(),np.degrees(r[:,5]).min(),np.degrees(r[:,5]).max(),D,z[14],z[15],z[11],z[12],S0[int(k)][0],(~ok).sum()])
out=np.array(out,float); np.save('referee/mine.npy',out); print(out.shape,time.time()-t0)
