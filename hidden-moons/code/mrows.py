"""fast rows: DR4's own along-scan residual per passage, two-body partials of the orbit, light shift, and the along-scan direction in space"""
import sys,os,glob,json,time,numpy as np,numba as nb; sys.path[:0]=['F:/Yark','F:/Masses']; os.chdir('F:/Masses')
from yfit import *; os.chdir('F:/Moons'); from fitter import lambert
S0={int(k):v for k,v in json.load(open('F:/Rulers/sizes.json'))['d'].items()}
def dia(n): v=S0.get(n); return 5. if v is None else v[1] if v[1] else 1329/np.sqrt(.12)*10**(-(v[0] or 14.)/5)
GMS=GMP[0]
@nb.njit(cache=True,fastmath=True)
def kep(x,v,dt,mu,out):
    """two-body motion, universal variable"""
    r0=np.sqrt((x**2).sum()); vr=(x*v).sum()/r0; al=2/r0-(v**2).sum()/mu; sm=np.sqrt(mu)
    for k in range(len(dt)):
        c=sm*al*dt[k]
        for it in range(50):
            z=al*c*c
            if z>1e-8: sz=np.sqrt(z); C=(1-np.cos(sz))/z; S=(sz-np.sin(sz))/(sz*z)
            else: C=.5-z/24; S=1/6-z/120
            F=r0*vr/sm*c*c*C+(1-al*r0)*c**3*S+r0*c-sm*dt[k]; d=r0*vr/sm*c*(1-z*S)+(1-al*r0)*c*c*C+r0; h=F/d; c-=h
            if abs(h)<1e-11: break
        z=al*c*c
        if z>1e-8: sz=np.sqrt(z); C=(1-np.cos(sz))/z; S=(sz-np.sin(sz))/(sz*z)
        else: C=.5-z/24; S=1/6-z/120
        f=1-c*c/r0*C; g=dt[k]-c**3*S/sm
        for a in range(3): out[k,a]=f*x[a]+g*v[a]
def rows(n,a,tid):
    """per passage: 0 n,1 t,2 var random,3 var systematic,4 mas per km,5 phase,6 CCDs,7 residual,8-13 orbit,14 S,15 S90,16 kept,17 G,18 a,19-21 along-scan unit vector"""
    D=dia(n); ok=(a[:,20]!=1)&np.isfinite(a[:,2])&np.isfinite(a[:,4])&np.isfinite(a[:,19]); a,tid=a[ok],tid[ok]
    if len(a)<30: return None
    t=tcb2tdb(2455197.5+a[:,1]); u,ea,ed=unit(a[:,2],a[:,3]); pa=np.radians(a[:,10]); s,c=np.sin(pa),np.cos(pa); A=s[:,None]*ea+c[:,None]*ed; vr=(s*a[:,4])**2+(c*a[:,5])**2+2*s*c*a[:,6]*a[:,4]*a[:,5]; vs=(s*a[:,7])**2+(c*a[:,8])**2+2*s*c*a[:,9]*a[:,7]*a[:,8]
    U,first,inv=np.unique(tid,return_index=True,return_inverse=True); o=[]; idx=[]
    for k in range(len(U)):
        w=np.nonzero(inv==k)[0]; r=a[w,19]; m=np.median(r); w2=w[abs(r-m)<5*np.sqrt(vr[w])+.3]; w2=w2 if len(w2) else w; W=1/vr[w2]; o.append((t[w2].mean(),1/W.sum(),np.median(vs[w2]),len(w2),(W*a[w2,19]).sum()/W.sum())); idx.append(w2[len(w2)//2])
    o=np.array(o); idx=np.array(idx); t0,x,v=start(n); S=np.array([pl(q)[0][0] for q in o[:,0]]); P,V=pl(t0); hx,hv=x-P[0],v-V[0]; N=len(o); X=np.zeros((7,N,3)); dt=o[:,0]-t0
    kep(hx,hv,dt,GMS,X[0]); ex,ev=1e-5,1e-7
    for j in range(6): q,w=hx.copy(),hv.copy(); (q if j<3 else w)[j%3]+=(ex if j<3 else ev); kep(q,w,dt,GMS,X[j+1])
    O=a[idx,11:14]*(1-LB); d=X[0]+S-O; dist=np.linalg.norm(d,axis=1); uu=u[idx]; AA=A[idx]; hs=uu*dist[:,None]+O-S; r=np.linalg.norm(hs,axis=1); al=np.arccos(np.clip((hs*uu).sum(1)/r,-1,1)); p=-hs; p-=(p*uu).sum(1)[:,None]*uu; p/=np.linalg.norm(p,axis=1)[:,None]+1e-30; ph=p*(lambert(al)*.5/AU/dist)[:,None]
    H=np.stack([((X[j+1]-X[0])/(ex if j<3 else ev)*AA).sum(1)/dist/MAS for j in range(6)],1); el=1/(2/np.linalg.norm(hx)-hv@hv/GMS)
    return np.c_[np.full(N,n),o[:,0],o[:,1],o[:,2],1/AU/dist/MAS,al,o[:,3],o[:,4],H,(ph*AA).sum(1)/MAS,(np.cross(uu,ph)*AA).sum(1)/MAS,np.ones(N),np.full(N,np.nanmedian(a[:,17])),np.full(N,el),AA]
def files(): return sorted(glob.glob('F:/Rulers/gaia/r*[0-9].npy')+glob.glob('F:/Masses/gaia/k*[0-9].npy')+glob.glob('F:/Yark/gaia/*[0-9].npy'))
if __name__=='__main__':
    part,of=int(sys.argv[1]),int(sys.argv[2]); t0=time.time(); seen=set(); bad={}; F=files(); os.makedirs('rows',exist_ok=True); tot=0
    for i,f in enumerate(F):
        if i%of!=part: continue
        g='rows/%s_%s'%(f.replace('\\','/').split('/')[1],os.path.basename(f))
        if os.path.exists(g): continue
        a=np.load(f); t=np.load(f.replace('.npy','_t.npy')); o=np.lexsort((a[:,1],a[:,0])); a,t=a[o],t[o]; nn,s=np.unique(a[:,0],return_index=True); out=[]
        for n,b,e in zip(nn,s,np.r_[s[1:],len(a)]):
            try:
                q=rows(int(n),a[b:e],t[b:e])
                if q is not None: out.append(q.astype(np.float64))
            except Exception as x: bad[repr(x)[:50]]=bad.get(repr(x)[:50],0)+1
        if out: np.save(g,np.concatenate(out)); tot+=len(out)
        if i%10==part%10 or i<4: print(i,len(F),tot,'%.0f s'%(time.time()-t0),bad,flush=True)
    print('DONE',tot,bad)
