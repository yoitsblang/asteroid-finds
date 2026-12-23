"""Pass 2: picture-by-picture calibration from all other asteroids, then refit and block averages. usage: pass2.py field | pass2.py blocks CHUNK..."""
from pass1 import *; from geo import _X
OFF=np.full(14,.25); OFF[2]=0.; OUT='F:/AsteroidPairs/comet/out2/'; os.makedirs(OUT,exist_ok=True); NB=60; W=.04
CH=[int(f[:3]) for f in sorted(os.listdir(O)) if f.endswith('.npy') and f[:3].isdigit()]; N0=2455400
def fid(A,Z,g): return ((np.floor(A['t'][g]-OFF[A['s'][g]]).astype(np.int64)-N0)*7680+Z['cell'][g])*4096+A['s'][g].astype(np.int64)*256+A['b'][g]
@nb.njit(cache=True)
def addh(H,ix,e):
    for i in range(len(ix)):
        k=int((e[i]/1000.+1.2)/.04)
        if 0<=k<60: H[ix[i],k]+=1
@nb.njit(cache=True)
def medh(H,M,N):
    for i in range(len(H)):
        n=0
        for k in range(60): n+=H[i,k]
        N[i]=n
        if n==0: M[i]=0; continue
        c=0.; h=n/2
        for k in range(60):
            if c+H[i,k]>=h: M[i]=-1.2+.04*(k+(h-c)/H[i,k]); break
            c+=H[i,k]
@nb.njit(cache=True)
def blocks(t,e,pred,kid,fam,lim,al,r,pab,out,no,n,sc):
    """t sorted. kid small int per row with family fam[k] and faint limit lim[k]. writes rows to out"""
    N=len(t); nk=len(fam); i=0; sea0=t[0]
    while i<N:
        j=i+1; b=int((t[i]-sea0)//30)
        while j<N and t[j]-t[j-1]<=70 and int((t[j]-sea0)//30)==b: j+=1
        M=np.empty(nk); E=np.empty(nk); F=np.empty(nk,np.int64); c=0; tot=0
        for k in range(nk):
            q=np.array([h for h in range(i,j) if kid[h]==k and pred[h]<lim[k]-.7],np.int64)
            if len(q)<3: continue
            nn=len(np.unique(np.floor(t[q]+.3)))
            if nn<2: continue
            M[c]=np.median(e[q]); E[c]=1.25*max(sc,.05)/np.sqrt(len(q)); F[c]=fam[k]; c+=1; tot+=len(q)
        if c>0:
            nn=len(np.unique(np.floor(t[i:j]+.3))); nf=len(np.unique(F[:c])); D=np.median(M[:c])
            if (c>=2 or nn>=4) and abs(D)>.12:
                out[no,0]=n; out[no,1]=t[i:j].mean(); out[no,2]=D; out[no,3]=np.sqrt(1/np.sum(1/E[:c]**2)); out[no,4]=c; out[no,5]=nf; out[no,6]=nn; out[no,7]=tot; out[no,8]=M[:c].min(); out[no,9]=M[:c].max(); out[no,10]=r[i:j].mean(); out[no,11]=np.degrees(al[i:j].mean()); out[no,12]=pred[i:j].mean(); out[no,13]=np.degrees(pab[(i+j)//2]); out[no,14]=sc; no+=1
        if j<N and t[j]-t[j-1]>70: sea0=t[j]
        i=j
    return no
DT2=np.dtype([('n','u4'),('t','f8'),('d','f4'),('e','f4'),('nk','i4'),('nf','i4'),('nn','i4'),('no','i4'),('lo','f4'),('hi','f4'),('r','f4'),('al','f4'),('pre','f4'),('lon','f4'),('scat','f4'),('H','f4'),('a','f4'),('ecc','f4')])
if __name__=='__main__':
    if sys.argv[1]=='field':
        t0=time.time(); U=np.empty(0,np.int64)
        for c in CH:
            A=np.load(PH+f'{c:03d}.npy',mmap_mode='r'); Z=np.load(O+f'{c:03d}.npy'); g=np.nonzero(Z['e']!=BAD)[0]; A=np.asarray(A); u=np.unique(fid(A,Z,g)); U=np.union1d(U,u); print(c,len(g),len(U),'%.0f s'%(time.time()-t0),flush=True)
        H=np.zeros((len(U),NB),np.uint16)
        for c in CH:
            A=np.load(PH+f'{c:03d}.npy'); Z=np.load(O+f'{c:03d}.npy'); g=np.nonzero(Z['e']!=BAD)[0]; addh(H,np.searchsorted(U,fid(A,Z,g)),Z['e'][g]); print('hist',c,'%.0f s'%(time.time()-t0),flush=True)
        M=np.zeros(len(U),np.float32); N=np.zeros(len(U),np.int32); medh(H,M,N); np.save(O+'U.npy',U); np.save(O+'M.npy',M); np.save(O+'N.npy',N); g=N>=30; print('DONE fields',len(U),'with 30+',g.sum(),'spread of picture errors %.3f'%M[g].std(),'beyond 0.1:',(abs(M[g])>.1).mean(),'beyond 0.3:',(abs(M[g])>.3).mean())
    else:
        U,M,N=(np.load(O+x+'.npy') for x in 'UMN'); C=M*N/(N+18.)
        for c in sys.argv[2:]:
            t0=time.time(); A=np.load(PH+f'{int(c):03d}.npy'); Z=np.load(O+f'{int(c):03d}.npy'); g=np.nonzero(Z['e']!=BAD)[0]; A=A[g]; Z=Z[g]; cor=C[np.searchsorted(U,fid(A,Z,np.arange(len(A))))]; key=FAMK[A['s']]*256+A['b']; K,kk=np.unique(key,return_inverse=True); lim=np.array([np.quantile(A['m'][kk==k],.93) for k in range(len(K))]); u,i0=np.unique(A['n'],return_index=True); i1=np.r_[i0[1:],len(A)]; out=np.empty((3000000,15)); no=0; s1=[]; s2=[]; e2=np.empty(len(A),np.int16)
            for n,p,q in zip(u,i0,i1):
                o=p+np.argsort(A['t'][p:q],kind='stable'); t=A['t'][o]; dm=Z['dm'][o].astype(float); m=A['m'][o]-dm-cor[o]; ks,ki=np.unique(kk[o],return_inverse=True); al=Z['al'][o].astype(float); pab=Z['pab'][o].astype(float); e=fit(m,al,pab,ki.astype(np.int64),len(ks),nsea(t)>=6); sc=1.4826*np.median(abs(e)); s1.append(1.4826*np.median(abs(Z['e'][o]/1000.))); s2.append(sc); e2[o]=np.clip(e*1000,-30000,30000); no=blocks(t,e,m-e+dm,ki.astype(np.int64),K[ks]//256,lim[ks],al,Z['r'][o].astype(float),pab,out,no,n,sc)
            r=np.zeros(no,DT2)
            for k,nm in enumerate(('n','t','d','e','nk','nf','nn','no','lo','hi','r','al','pre','lon','scat')): r[nm]=out[:no,k]
            X=_X[NUM[r['n']]]; r['H']=X[:,6]; r['a']=X[:,0]; r['ecc']=X[:,1]; np.save(OUT+f'c{int(c):03d}.npy',r); np.save(O+f'e2_{int(c):03d}.npy',e2); print('DONE',c,len(u),'asteroids; typical scatter before %.3f after %.3f'%(np.median(s1),np.median(s2)),'blocks',no,'%.0f s'%(time.time()-t0),flush=True)
