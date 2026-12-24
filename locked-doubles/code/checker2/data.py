import sys; sys.path.insert(0,'F:/Lopside/referee2'); from fold import clean,W; import numpy as np
def tess(n,s,nseg,db=.01,ap=2):
    P0={1365:31.4655,49938:25.105,6674:36.565,9670:22.383}[n]; R,y,e,r,ph,*_=clean(n,s,ap=ap,nh=16 if s<90 or n==6674 else 12); T=R[:,0]; sg=np.minimum(((T-T[0])/(T[-1]-T[0])*nseg).astype(int),nseg-1); O=[]
    for g in range(nseg):
        k=sg==g; tm=T[k].mean(); u=(T-2460000)*24/P0; b=np.floor(((u)%1)/db).astype(int)
        for z in np.unique(b[k]):
            q=k&(b==z); w=1/np.hypot(e[q],.01)**2; f=10**(-.4*y[q]); mf=np.sum(f*w)/w.sum(); sf=np.sqrt(1/w.sum()); 
            sc=f.std()/np.sqrt(q.sum()) if q.sum()>2 else 0
            # time: nearest turn to segment mean having that phase
            uu=np.sum((u[q]%1)*w)/w.sum(); N=np.round(u[k].mean()-uu); t=(N+uu)*P0/24+2460000; i=np.argmin(abs(T-t)); al=R[i,4]; O.append([t,-2.5*np.log10(mf),max(sf,sc),al,*R[i,5:8],*R[i,8:11],s,g])
    return np.array(O)
if __name__=='__main__':
    H=np.vstack([tess(1365,70,3),tess(1365,71,3),tess(1365,90,2),tess(1365,91,1)]); np.save('d_1365.npy',H); print(H.shape,[(s,(H[:,10]==s).sum(),np.median(H[H[:,10]==s,2]).round(4)) for s in (70,71,90,91)]); K=tess(49938,68,3); np.save('d_49938.npy',K); print(K.shape,np.median(K[:,2]))
