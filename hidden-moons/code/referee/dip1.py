import pickle,numpy as np,sys
def raw(f):
    L=pickle.load(open('F:/Moons/tess/lc/'+f+'.pkl','rb')); t,F,N,B,V=(np.asarray(L[k],float) for k in 'tFNBV'); g=np.isfinite(F*N*B); t,F,N,B,V=(x[g] for x in(t,F,N,B,V)); y=F*10**(.4*(V-np.median(V))); return t-2459000,y/np.median(y),N,B,L
def clean(t,y,N,B,f0,nh=8,kn=2.,mask=None,cut=8,skyreg=False):
    """spin harmonics + broken line trend, weighted by nothing, points in mask not used in the fit"""
    K=np.arange(t[0],t[-1]+kn,kn); S=np.maximum(0,1-abs(t[:,None]-K)/kn); S=S[:,S.sum(0)>0]; T=np.ptp(t); best=None
    for f in f0+np.linspace(-1/T,1/T,21) if f0 else [0]:
        A=[S]+([np.c_[np.cos(2*np.pi*f*j*t),np.sin(2*np.pi*f*j*t)] for j in range(1,nh+1)] if f0 else [])
        if skyreg: b=np.log(B-B.min()+50); A.append(np.c_[b,b*b])
        A=np.concatenate(A,1); g=np.isfinite(y) if mask is None else ~mask; g=g&(N<3*np.median(N))
        for _ in range(4): x=np.linalg.lstsq(A[g],y[g],rcond=1e-9)[0]; e=y-A@x; s=1.4826*np.median(abs(e[g])); g2=(abs(e)<cut*s)&(N<3*np.median(N)); g=g2 if mask is None else g2&~mask
        c=np.minimum((e/s)**2,16)[N<3*np.median(N)].sum()*s*s
        if best is None or c<best[0]: best=(c,f,e,s,x)
    return best[1:]
def boxz(t,e,s,w=.1213,step=.02,minfrac=.6,dt=1/144.):
    c=np.arange(t[0],t[-1],step); a=np.searchsorted(t,c-w/2); b=np.searchsorted(t,c+w/2); C=np.r_[0,np.cumsum(e)]; n=b-a; ok=n>=minfrac*w/dt; m=np.full(len(c),np.nan); m[ok]=(C[b]-C[a])[ok]/n[ok]; return c,m,n
if __name__=='__main__':
    t,y,N,B,L=raw('2786_48_1_4'); D=[610.547,614.976,616.863,621.312,627.63,629.511]
    # 1 raw box over exactly one turn, no model at all
    c,m,n=boxz(t,y,1); 
    print('raw one-turn mean (no spin removal, no cut): value at the dips and the mean of 0.2-0.5 d on both sides')
    for d in D: i=abs(c-d).argmin(); q=(abs(c-d)>.2)&(abs(c-d)<.5)&np.isfinite(m); print('  %.3f: %.3f against %.3f +- %.3f (scatter of the box means) -> %.3f'%(d,m[i],np.mean(m[q]),np.std(m[q]),m[i]-np.mean(m[q])))
    for nh,kn,sk in ((8,2.,False),(4,3.,False),(12,1.2,False),(8,2.,True)):
        f,e,s,x=clean(t,y,N,B,24/2.911,nh,kn,skyreg=sk); ok=N<3*np.median(N); c,m,n=boxz(t[ok],e[ok],s,w=.104); z=m/(s/np.sqrt(n)); sc=1.4826*np.nanmedian(abs(m-np.nanmedian(m))); 
        def ext(sign):
            q=np.where(np.isfinite(m),sign*m,-9).copy(); o=[]
            for _ in range(9): i=q.argmax(); o.append((round(c[i],2),round(sign*q[i],3),round(z[i],1),round(q[i]/sc,1))); q[abs(c-c[i])<.25]=-9
            return o
        print('harmonics %d knots %.1f sky %s: spin %.4f h, noise per point %.4f, box scatter %.4f (white would be %.4f)'%(nh,kn,sk,24/f,s,sc,s/np.sqrt(np.nanmedian(n)))); print('   deepest :',ext(-1)); print('   highest :',ext(1))
