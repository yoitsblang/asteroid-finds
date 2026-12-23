"""Real push or a constant shift between Gaia and the ground telescopes? For every asteroid of test B: what a constant shift of 1 mas along its path (ground against Gaia) would look like as a push in the old and in the new data. Then one common fit of push and shift."""
import glob,pickle,os,sys,numpy as np; from comb import ground,sol,X05,T0G; from lspk import pl,GMP
import spintest as SM; from spintest import *; GM=GMP[0]
def kepler(r0,v0,dt):
    """two-body motion for the direction of the path (universal variable)"""
    r=np.linalg.norm(r0); al=2/r-v0@v0/GM; rv=r0@v0/np.sqrt(GM); X=np.sqrt(GM)*al*dt
    for _ in range(30):
        z=al*X*X; sz=np.sqrt(z); Cz=(1-np.cos(sz))/z; Sz=(sz-np.sin(sz))/sz**3; F=rv*X*X*Cz+(1-al*r)*X**3*Sz+r*X-np.sqrt(GM)*dt; dF=rv*X*(1-z*Sz)+(1-al*r)*X*X*Cz+r; d=F/dF; X-=d
        if np.abs(d).max()<1e-10: break
    z=al*X*X; sz=np.sqrt(z); Cz=(1-np.cos(sz))/z; Sz=(sz-np.sin(sz))/sz**3; f=1-X*X/r*Cz; g=dt-X**3*Sz/np.sqrt(GM); R=f[:,None]*r0+g[:,None]*v0; rr=np.linalg.norm(R,axis=1); fd=np.sqrt(GM)/(rr*r)*X*(z*Sz-1); gd=1-X*X/rr*Cz; return R,fd[:,None]*r0+gd[:,None]*v0
te=np.linspace(2449000,2461400,12401); PE=np.array([[*pl(t)[0][3],*pl(t)[0][0]] for t in te[::4]]); te=te[::4]
def eph(t): return np.stack([np.interp(t,te,PE[:,k]) for k in range(6)],1)
want={int(n):i for i,n in enumerate(T[:,0]) if ok[i]}; out=[]; lim=int(sys.argv[1]) if len(sys.argv)>1 else 10**9
for f in sorted(glob.glob('night/[sy]*.pkl')):
    P=pickle.load(open('out/'+os.path.basename(f),'rb')); N=pickle.load(open(f,'rb'))
    for n,q in P.items():
        if n not in want or n not in N: continue
        o=N[n].astype(float).copy(); o=o[np.isfinite(o[:,4])]; t=o[:,0]+2451545; e=eph(t); p0,v0=pl(q['t0']); r0=q['x']-p0[0]; w0=q['v']-v0[0]; Rr,Vv=kepler(r0,w0,t-q['t0']); d=Rr+e[:,3:]-e[:,:3]; d/=np.linalg.norm(d,axis=1)[:,None]; a_=np.arctan2(d[:,1],d[:,0]); b_=np.arcsin(d[:,2]); ea=np.c_[-np.sin(a_),np.cos(a_),0*a_]; ed=np.c_[-np.sin(b_)*np.cos(a_),-np.sin(b_)*np.sin(a_),np.cos(b_)]; V=Vv/np.linalg.norm(Vv,axis=1)[:,None]; dirv=np.c_[(V*ea).sum(1),(V*ed).sum(1)]
        R=q['R'].copy(); R[:,9]=0; Z=np.zeros(9); row=[n]
        keep=o[:,4:6].copy()
        for sel in (lambda o:o[:,0]<T0G,lambda o:(o[:,0]>=T0G)&(o[:,1]!=X05)):
            E=ground(np.asarray(o,np.float32),Z,sel)          # the real rows fix which nights and weights are used
            if not E: row+=[np.nan]; continue
            o2=o.copy(); o2[:,4:6]+=dirv*50; E2=ground(np.asarray(o2,np.float32),Z,sel); x1=sol([R,E[0]],[0,1,2,3,4,5,6])[0]; x2=sol([R,E2[0]],[0,1,2,3,4,5,6])[0]; row+=[(x2-x1)*q['k']/50]
        out.append(row)
    print(f,len(out),flush=True)
    if len(out)>=lim: break
np.save('shift.npy',np.array(out)) if lim>10**8 else None; S_=np.array(out); print('push that a 1 mas shift imitates, AU/Myr: old data median %.2e, new data median %.2e'%tuple(np.nanmedian(S_[:,1:],0)))
