"""Pass 1: geometry, model residual and sky patch for every measurement. usage: pass1.py CHUNK..."""
import sys,os,time; sys.path.insert(0,'F:/AsteroidPairs/fast'); from geo import *
O='F:/AsteroidPairs/comet/p1/'; os.makedirs(O,exist_ok=True)
DT1=np.dtype([('dm','f4'),('al','f4'),('pab','f4'),('r','f4'),('cell','i4'),('e','i2')]); BAD=-32000
@nb.njit(cache=True,fastmath=True)
def geom(who,t,node,t0,EA,mu,r_,d_,al,pab,cell):
    r=np.empty(3); v=np.empty(3); e=np.empty(3)
    for i in range(len(t)):
        tt=t[i]+leap(t[i]); k=int(tt-EA[0,0]); u=tt-EA[k,0]
        for z in range(3): e[z]=(2*u**3-3*u**2+1)*EA[k,1+z]+(u**3-2*u**2+u)*EA[k,4+z]+(3*u**2-2*u**3)*EA[k+1,1+z]+(u**3-u**2)*EA[k+1,4+z]
        tau=0.
        for it in range(2):
            x=(t0-(tt-tau))/NODE; j=int(round(x)); j=min(max(j,0),len(node)-1)
            for z in range(3): r[z]=node[j,who[i],z]; v[z]=node[j,who[i],3+z]
            kep(r,v,mu,(tt-tau)-(t0-j*NODE)); R=np.sqrt((r*r).sum()); dd=np.sqrt(((r-e)**2).sum()); tau=dd/173.1446326846693
        r_[i]=R; d_[i]=dd; c=((r*(r-e)).sum())/(R*dd); al[i]=np.arccos(min(1.,max(-1.,c))); a=r/R+(r-e)/dd; pab[i]=np.arctan2(a[1],a[0])
        q=(r-e)/dd; la=np.degrees(np.arcsin(q[2])); lo=np.degrees(np.arctan2(q[1],q[0]))%360; b=int((la+90)/3); nl=max(1,int(120*np.cos(np.radians(b*3-88.5)))); cell[i]=b*128+min(int(lo/360*nl),nl-1)
@nb.njit(cache=True)
def fit(m,al,pab,key,nk,use_pab):
    """robust: level per key + slope*al + 2 terms of viewing direction; returns residual. m,al,pab f8; key small ints"""
    n=len(m); lev=np.zeros(nk); sl=0.; c=0.; s=0.; w=np.ones(n); c2=np.cos(2*pab); s2=np.sin(2*pab); o=np.argsort(key,kind='mergesort'); st=np.searchsorted(key[o],np.arange(nk+1)); p=3 if use_pab else 1; e=np.empty(n)
    for it in range(9):
        for i in range(n): e[i]=m[i]-sl*al[i]-c*c2[i]-s*s2[i]
        for k in range(nk):
            q=o[st[k]:st[k+1]]; lev[k]=np.median(e[q]); e[q]-=lev[k]
        if it==8: break
        sc=max(1.4826*np.median(np.abs(e)),.03); A=np.zeros((p,p)); b=np.zeros(p)
        for i in range(n): x=abs(e[i]); w[i]=1. if x<1.5*sc else 1.5*sc/x if x<4*sc else 0.
        for k in range(nk):
            W=0.;M0=0.;M1=0.;M2=0.
            for h in range(st[k],st[k+1]): i=o[h]; W+=w[i]; M0+=w[i]*al[i]; M1+=w[i]*c2[i]; M2+=w[i]*s2[i]
            if W<=0: continue
            M0/=W;M1/=W;M2/=W; v=np.empty(3)
            for h in range(st[k],st[k+1]):
                i=o[h]; v[0]=al[i]-M0; v[1]=c2[i]-M1; v[2]=s2[i]-M2
                for j in range(p):
                    b[j]+=w[i]*v[j]*e[i]
                    for l in range(p): A[j,l]+=w[i]*v[j]*v[l]
        for j in range(p): A[j,j]+=1.+1e-6*n
        x=np.linalg.solve(A,b); sl=min(max(sl+x[0],-1.5),1.5)
        if p==3: c=min(max(c+x[1],-.4),.4); s=min(max(s+x[2],-.4),.4)
    return e
@nb.njit(cache=True)
def nsea(T):
    k=1
    for i in range(1,len(T)):
        if T[i]-T[i-1]>70: k+=1
    return k
FAMK=np.array([0,0,0,0,0,1,2,2,3,4,5,6,7,8],np.int64)
if __name__=='__main__':
    for c in sys.argv[1:]:
        f=O+f'{int(c):03d}.npy'
        if os.path.exists(f): continue
        A=np.load(PH+f'{int(c):03d}.npy'); Z=np.zeros(len(A),DT1); Z['e']=BAD; u,i0=np.unique(A['n'],return_index=True); i1=np.r_[i0[1:],len(A)]; ok=((i1-i0)>=60)&(NUM[np.minimum(u,999999)]>=0); u,i0,i1=u[ok],i0[ok],i1[ok]; t0=time.time(); used=0
        for b in range(0,len(u),1000):
            I=np.concatenate([np.arange(p,q) for p,q in zip(i0[b:b+1000],i1[b:b+1000])]); I=I[(A['t'][I]>2455400)&(FAMK[A['s'][I]]!=8)]
            if not len(I): continue
            a=A[I]; v,w=np.unique(a['n'],return_inverse=True); o=[np.empty(len(I)) for _ in range(4)]; ce=np.empty(len(I),np.int64); geom(w,a['t'],nodes(NUM[v],2455400.),T0,EA,K2,*o,ce); r,d,al,pab=o; dm=5*np.log10(r*d)+hg(al); m=a['m']-dm; key=FAMK[a['s']]*256+a['b']; e=np.full(len(I),np.nan); j0=np.searchsorted(w,np.arange(len(v)+1))
            for p,q in zip(j0[:-1],j0[1:]):
                if q-p<60: continue
                ns=nsea(np.sort(a['t'][p:q]))
                if ns<3: continue
                ks,kk=np.unique(key[p:q],return_inverse=True); e[p:q]=fit(m[p:q].astype(float),al[p:q],pab[p:q],kk.astype(np.int64),len(ks),ns>=6); used+=1
            z=np.zeros(len(I),DT1); z['dm']=dm; z['al']=al; z['pab']=pab; z['r']=r; z['cell']=ce; z['e']=np.where(np.isfinite(e),np.clip(np.nan_to_num(e)*1000,-30000,30000),BAD).round(); Z[I]=z
            if b%10000==0: print(c,b,len(u),used,'%.0f s'%(time.time()-t0),flush=True)
        np.save(f,Z); print('DONE',c,used,len(A),'%.0f s'%(time.time()-t0),flush=True)
