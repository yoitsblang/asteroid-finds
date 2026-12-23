"""Second ruler (brightness dependent) on top of the picture ruler, then blocks again. usage: pass3.py mag | pass3.py blocks CHUNK..."""
from pass2 import *; from geo import _X
OUT='F:/AsteroidPairs/comet/out3/'; os.makedirs(OUT,exist_ok=True)
SB={}; 
def load(c):
    A=np.load(PH+f'{int(c):03d}.npy'); Z=np.load(O+f'{int(c):03d}.npy'); g=np.nonzero(Z['e']!=BAD)[0]; A=A[g]; Z=Z[g]; e2=np.load(O+f'e2_{int(c):03d}.npy'); return A,Z,e2
def kid(A,e,cor):  # survey site, filter, 10 days, expected brightness step
    pr=A['m']-e/1000.-cor; b=np.clip(((pr-12)/.4).astype(int),0,29); w=((A['t']-N0)/10).astype(np.int64); return ((w*32+b)*16+A['s'])*128+A['b']
if __name__=='__main__':
    U,M,N=(np.load(O+x+'.npy') for x in 'UMN'); C=M*N/(N+18.)
    if sys.argv[1]=='mag':
        Q=np.empty(0,np.int64); K=[]
        for c in range(18):
            A,Z,e=load(c); cor=C[np.searchsorted(U,fid(A,Z,np.arange(len(A))))]; k=kid(A,e,cor); np.save(O+f'k_{c:03d}.npy',k); np.save(O+f'cor_{c:03d}.npy',cor.astype(np.float32)); Q=np.union1d(Q,np.unique(k)); print(c,len(Q),flush=True)
        H=np.zeros((len(Q),60),np.uint32)
        @nb.njit
        def ah(H,ix,e):
            for i in range(len(ix)):
                j=int((e[i]/1000.+1.2)/.04)
                if 0<=j<60: H[ix[i],j]+=1
        for c in range(18): ah(H,np.searchsorted(Q,np.load(O+f'k_{c:03d}.npy')),np.load(O+f'e2_{c:03d}.npy'))
        m=np.zeros(len(Q),np.float32); n=np.zeros(len(Q),np.int32); medh(H,m,n); np.save(O+'Q.npy',Q); np.save(O+'Qm.npy',m); np.save(O+'Qn.npy',n); g=n>300; print('DONE',len(Q),'bins; spread %.3f'%m[g].std()); 
        # which survey was off in 2018
        s=(Q>>7)&15; w=(Q>>11>>5); b=(Q>>11)&31
        for S in range(13):
            for y0,y1 in ((2458180,2458300),(2458600,2458900),(2460300,2460600)):
                x=g&(s==S)&(w*10+N0>=y0)&(w*10+N0<y1)
                if x.any(): print(S,y0,' '.join('%.1f:%+.2f'%(12+.4*q+.2,np.average(m[x&(b==q)],weights=n[x&(b==q)])) for q in range(10,28) if (x&(b==q)).any()))
    else:
        Q,m,n=(np.load(O+x+'.npy') for x in ('Q','Qm','Qn')); D=m*n/(n+30.)
        for c in sys.argv[2:]:
            t0=time.time(); A,Z,_=load(c); cor=np.load(O+f'cor_{int(c):03d}.npy')+D[np.searchsorted(Q,np.load(O+f'k_{int(c):03d}.npy'))]; key=FAMK[A['s']]*256+A['b']; K,kk=np.unique(key,return_inverse=True); lim=np.array([np.quantile(A['m'][kk==k],.93) for k in range(len(K))]); u,i0=np.unique(A['n'],return_index=True); i1=np.r_[i0[1:],len(A)]; out=np.empty((3000000,15)); no=0; s2=[]; e3=np.empty(len(A),np.int16)
            for nn,p,q in zip(u,i0,i1):
                o=p+np.argsort(A['t'][p:q],kind='stable'); t=A['t'][o]; dm=Z['dm'][o].astype(float); mm=A['m'][o]-dm-cor[o]; ks,ki=np.unique(kk[o],return_inverse=True); al=Z['al'][o].astype(float); pab=Z['pab'][o].astype(float); e=fit(mm,al,pab,ki.astype(np.int64),len(ks),nsea(t)>=6); sc=1.4826*np.median(abs(e)); s2.append(sc); e3[o]=np.clip(e*1000,-30000,30000); no=blocks(t,e,mm-e+dm,ki.astype(np.int64),K[ks]//256,lim[ks],al,Z['r'][o].astype(float),pab,out,no,nn,sc)
            r=np.zeros(no,DT2)
            for k,nm in enumerate(('n','t','d','e','nk','nf','nn','no','lo','hi','r','al','pre','lon','scat')): r[nm]=out[:no,k]
            X=_X[NUM[r['n']]]; r['H']=X[:,6]; r['a']=X[:,0]; r['ecc']=X[:,1]; np.save(OUT+f'c{int(c):03d}.npy',r); np.save(O+f'e3_{int(c):03d}.npy',e3); print('DONE',c,len(u),'scatter %.3f'%np.median(s2),'blocks',no,'%.0f s'%(time.time()-t0),flush=True)
