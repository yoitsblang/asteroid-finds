"""rows.py PART OF: Gaia DR4 passages of all asteroids with a DAMIT model. Columns: 0 n,1 t(TDB),2 var random,3 var systematic,4 mas per km,5 phase,6 CCDs,7 residual along scan (mas),8-13 orbit partials,14 G,15-17 along-scan unit vector,18-20 direction asteroid->Sun,21-23 direction asteroid->Gaia,24 distance AU,25 heliocentric AU  (vectors: ICRF)"""
import sys,os; sys.path[:0]=['F:/Moons']; from mrows import *
os.chdir('F:/Lopside'); want=set(np.load('want_big.npy').tolist())
def go(n,a,tid):
    ok=(a[:,20]!=1)&np.isfinite(a[:,2])&np.isfinite(a[:,4])&np.isfinite(a[:,19]); a,tid=a[ok],tid[ok]
    if len(a)<30: return None
    t=tcb2tdb(2455197.5+a[:,1]); u,ea,ed=unit(a[:,2],a[:,3]); pa=np.radians(a[:,10]); s,c=np.sin(pa),np.cos(pa); A=s[:,None]*ea+c[:,None]*ed; vr=(s*a[:,4])**2+(c*a[:,5])**2+2*s*c*a[:,6]*a[:,4]*a[:,5]; vs=(s*a[:,7])**2+(c*a[:,8])**2+2*s*c*a[:,9]*a[:,7]*a[:,8]
    U,inv=np.unique(tid,return_inverse=True); o=[]; idx=[]
    for k in range(len(U)):
        w=np.nonzero(inv==k)[0]; r=a[w,19]; m=np.median(r); w2=w[abs(r-m)<5*np.sqrt(vr[w])+.3]; w2=w2 if len(w2) else w; W=1/vr[w2]; o.append((t[w2].mean(),1/W.sum(),np.median(vs[w2]),len(w2),(W*a[w2,19]).sum()/W.sum(),np.nanmedian(a[w,17]))); idx.append(w2[len(w2)//2])
    o=np.array(o); idx=np.array(idx)
    if len(o)<20: return None
    t0,x,v=start(n); S=np.array([pl(q)[0][0] for q in o[:,0]]); P,V=pl(t0); hx,hv=x-P[0],v-V[0]; N=len(o); X=np.zeros((7,N,3)); dt=o[:,0]-t0; kep(hx,hv,dt,GMS,X[0]); ex,ev=1e-5,1e-7
    for j in range(6): q,w=hx.copy(),hv.copy(); (q if j<3 else w)[j%3]+=(ex if j<3 else ev); kep(q,w,dt,GMS,X[j+1])
    O=a[idx,11:14]*(1-LB); d=X[0]+S-O; dist=np.linalg.norm(d,axis=1); uu=u[idx]; AA=A[idx]; hs=uu*dist[:,None]+O-S; r=np.linalg.norm(hs,axis=1); al=np.arccos(np.clip((hs*uu).sum(1)/r,-1,1)); H=np.stack([((X[j+1]-X[0])/(ex if j<3 else ev)*AA).sum(1)/dist/MAS for j in range(6)],1)
    return np.c_[np.full(N,n),o[:,0],o[:,1],o[:,2],1/AU/dist/MAS,al,o[:,3],o[:,4],H,o[:,5],AA,-hs/r[:,None],-uu,dist,r]
if __name__=='__main__':
    part,of=int(sys.argv[1]),int(sys.argv[2]); os.makedirs('rows',exist_ok=True); F=files(); seen=0; bad={}; t0=time.time()
    for i,f in enumerate(F):
        if i%of!=part: continue
        g='rows/big_%s_%s'%(f.replace('\\','/').split('/')[1],os.path.basename(f))
        if os.path.exists(g): continue
        M=np.load(f,mmap_mode='r'); nn=np.array(M[:,0]).astype(int); U=[n for n in np.unique(nn) if int(n) in want]
        if not U: continue
        a=np.array(M); t=np.load(f.replace('.npy','_t.npy')); o=np.lexsort((a[:,1],a[:,0])); a,t=a[o],t[o]; b=np.searchsorted(a[:,0],U,'left'); e=np.searchsorted(a[:,0],U,'right'); out=[]
        for n,p,q in zip(U,b,e):
            try:
                x=go(int(n),a[p:q],t[p:q])
                if x is not None: out.append(x)
            except Exception as z: bad[repr(z)[:50]]=bad.get(repr(z)[:50],0)+1
        if out: np.save(g,np.concatenate(out)); seen+=len(out)
        print(i,len(F),seen,bad,'%.0f s'%(time.time()-t0),flush=True)
    print('DONE',seen)
