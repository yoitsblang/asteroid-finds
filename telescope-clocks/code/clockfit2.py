"""Clock error and air (colour) term together. For each telescope and stretch of time: residual = constant (per catalogue and half year) - clock x speed + k x (towards the zenith x tan z)."""
import numpy as np,sys
D=np.load('clock/rows.npy'); D=D[np.isfinite(D[:,12])]; K=(D[:,0].astype(np.int64)//32); st=K//256; code=lambda s:ord(s[0])*65536+ord(s[1])*256+ord(s[2]); yr=2000+D[:,1]/365.25; GC=[ord(c) for c in 'UVWX']
def fit(d,B=10,cols=(0,1),sea=2):
    for it in range(2): m=np.median(d[:,4:6],0); s=np.percentile(abs(d[:,4:6]-m),68,axis=0); d=d[(abs(d[:,4:6]-m)<3.5*s).all(1)]
    g=(d[:,0].astype(np.int64)//32%256)*1000+np.floor((d[:,1]/365.25+30)*sea).astype(int); _,g=np.unique(g,return_inverse=True); grp=(d[:,2].astype(int)*7919)%B; nc=len(cols)
    def parts(w,k):
        c=np.bincount(g[w])+1e-9; ce=lambda q:q-(np.bincount(g[w],q)/c)[g[w]]; X=np.stack([ce((-d[w,6+k],d[w,12+k])[j]) for j in cols],1); r=ce(d[w,4+k]); return X.T@X/s[k]**2,X.T@r/s[k]**2
    al=[[parts(grp==b,k) for k in (0,1)] for b in range(B)]; A=np.array([[p[0] for p in q] for q in al]); Y=np.array([[p[1] for p in q] for q in al])
    def so(w,u): return np.linalg.solve(A[w][:,list(u)].sum((0,1)),Y[w][:,list(u)].sum((0,1)))
    U=((0,1),(0,),(1,)); full=np.ones(B,bool); v=np.array([so(full,u) for u in U]); f=np.array([[so(np.arange(B)!=b,u) for u in U] for b in range(B)]); e=np.sqrt((B-1)/B*((f-f.mean(0))**2).sum(0)); return len(d),v,e,s
if __name__=='__main__':
    gc=np.isin(K%256,GC)
    for s in ('X05','T12','D29'):
        w=(st==code(s))&gc; n,v,e,_=fit(D[w]); print('%s n %d clock %+.3f +- %.3f (RA %+.3f +- %.3f, Dec %+.3f +- %.3f) air %+.1f +- %.1f mas'%(s,n,v[0,0],e[0,0],v[1,0],e[1,0],v[2,0],e[2,0],v[0,1],e[0,1]))
    for s in ('F51','F52','G96','703','T05','T08','M22','W68','I41'):
        print(s)
        for y in np.arange(2016,2027,1.):
            w=(st==code(s))&gc&(yr>=y)&(yr<y+1)
            if w.sum()>3000: n,v,e,_=fit(D[w]); h=[fit(D[w&(yr<y+.5)]),fit(D[w&(yr>=y+.5)])] if (w&(yr<y+.5)).sum()>2000 and (w&(yr>=y+.5)).sum()>2000 else None; print('   %d clock %+.2f +- %.2f (RA %+.2f, Dec %+.2f) air %+5.1f +- %.1f mas (RA %+5.1f, Dec %+5.1f)'%(y,v[0,0],e[0,0],v[1,0],v[2,0],v[0,1],e[0,1],v[1,1],v[2,1]),'| half years: '+' '.join('%+.2f'%q[1][0,0] for q in h) if h else '')
