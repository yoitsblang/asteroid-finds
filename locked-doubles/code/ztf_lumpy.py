"""CAN ONE LUMPY ROCK FAKE A PAIR? Real shapes from spacecraft and lumpy two-lobed bodies, light worked out with their own covers and shadows, put at the times, directions and noise of asteroid N, then the same three fits as multi.py.
lumpy.py N dist,dist shape shape ..   (needs multi_N_touch.pkl)"""
import sys,os,pickle,numpy as np,numba as nb,time
N0=int(sys.argv[1]); AS0=sys.argv[2]; SHP=sys.argv[3:]; L='F:/Lopside/lit/real/'; NT,NP=60,120
def tograd(P): # radius on a 3 degree grid of cell corners, from scattered surface points
    from scipy.spatial import cKDTree
    r=np.linalg.norm(P,axis=1); t=np.radians(np.linspace(0,180,NT+1)); p=np.radians(np.arange(NP)*360/NP); T_,F_=np.meshgrid(t,p,indexing='ij'); D=np.stack([np.sin(T_)*np.cos(F_),np.sin(T_)*np.sin(F_),np.cos(T_)],-1).reshape(-1,3); d,i=cKDTree(P/r[:,None]).query(D,k=4); w=1/(d+1e-4)**2; return ((r[i]*w).sum(1)/w.sum(1)).reshape(NT+1,NP)
def shape(nm):
    if nm=='eros': ls=open(L+'eros.tab').read().split('\n'); n=int(ls[0].split()[0]); P=np.array([[float(x) for x in l.split()[1:4]] for l in ls[1:n+1]]); return tograd(P)
    if nm in('ida','gaspra','mathilde'):
        a=np.loadtxt(L+{'ida':'243ida','gaspra':'951gaspra','mathilde':'253mathilde'}[nm]+'.tab'); la,lo=np.radians(a[:,0]),np.radians(a[:,1]); return tograd(np.c_[np.cos(la)*np.cos(lo),np.cos(la)*np.sin(lo),np.sin(la)]*a[:,2:3])
    k=int(nm[-1]); g=np.random.default_rng(k); q,el,ov=[(1.,.8,.12),(.85,.72,.06),(.7,.9,.05)][k]; t=np.radians(np.linspace(0,180,NT+1)); p=np.radians(np.arange(NP)*360/NP); T_,F_=np.meshgrid(t,p,indexing='ij'); D=np.stack([np.sin(T_)*np.cos(F_),np.sin(T_)*np.sin(F_),np.cos(T_)],-1)
    def ell(c,A): # farthest crossing of a ray from the origin with an ellipsoid centred at c on x
        B=1/np.array(A)**2; qa=(D*D*B).sum(-1); qb=-2*D[...,0]*c*B[0]; qc=c*c*B[0]-1; return (-qb+np.sqrt(np.maximum(qb*qb-4*qa*qc,0)))/2/qa
    r=np.maximum(ell(1-ov,(1,el,el*.95)),ell(-q*(1-ov),(q,q*el,q*el*.95))); lump=np.zeros(r.shape)
    for _ in range(40): v=g.normal(size=3); v/=np.linalg.norm(v); s=g.uniform(.15,.5); lump+=g.normal()*np.exp((D@v-1)/s**2)
    return r*(1+.06*lump/lump.std())
@nb.njit(fastmath=True)
def lk(R,x,y,z,r):
    t=np.arccos(min(1.,max(-1.,z/r)))/np.pi*NT; p=np.arctan2(y,x)/(2*np.pi)*NP
    if p<0: p+=NP
    i=min(int(t),NT-1); j=int(p)%NP; f=t-i; g=p-int(p); j2=(j+1)%NP; return (1-f)*((1-g)*R[i,j]+g*R[i,j2])+f*((1-g)*R[i+1,j]+g*R[i+1,j2])
@nb.njit(fastmath=True)
def cov(R,c,d,h,rm):
    for m in range(1,200):
        x=c[0]+d[0]*h*m; y=c[1]+d[1]*h*m; z=c[2]+d[2]*h*m; r=np.sqrt(x*x+y*y+z*z)
        if r>rm: return False
        if r<lk(R,x,y,z,r)*.985: return True
    return False
@nb.njit(fastmath=True)
def light(R,Ce,Nr,Sb,Ob,rm):
    o=np.zeros(len(Sb))
    for i in range(len(Sb)):
        s,b=Sb[i],Ob[i]; q=0.
        for f in range(len(Ce)):
            n=Nr[f]; a=n[0]*s[0]+n[1]*s[1]+n[2]*s[2]; m=n[0]*b[0]+n[1]*b[1]+n[2]*b[2]
            if a<=0 or m<=0: continue
            A=np.sqrt(n[0]**2+n[1]**2+n[2]**2)
            if cov(R,Ce[f],b,rm/28,rm) or cov(R,Ce[f],s,rm/28,rm): continue
            q+=a*m/A*(.1+A/(a+m))
        o[i]=q
    return o
def mesh(R):
    t=np.radians(np.linspace(0,180,NT+1)); p=np.radians(np.arange(NP+1)*360/NP); T_,F_=np.meshgrid(t,p,indexing='ij'); V=np.stack([np.sin(T_)*np.cos(F_),np.sin(T_)*np.sin(F_),np.cos(T_)],-1)*np.c_[R,R[:,:1]][...,None]
    a,b,c,d=V[:-1,:-1],V[1:,:-1],V[1:,1:],V[:-1,1:]; n=.5*np.cross(c-a,d-b).reshape(-1,3); ce=((a+b+c+d)/4).reshape(-1,3); return ce*1.004,n*np.sign((n*ce).sum(1))[:,None]
D0=pickle.load(open(f'F:/Lopside/ztf/multi_{N0}_touch.pkl','rb')); LC0=D0['LCS']; keys=[k for k in D0['out'] if k not in('one','touch')]; kb=min(keys,key=lambda k:D0['out'][k][0]); be=D0['out'][kb]; v0=be[3][:2]; r0=be[2][3]
print(f'{N0} REAL: one {D0["out"]["one"][1][0]:.0f} touching {D0["out"]["touch"][0]:.0f} apart {be[0]:.0f} (at {kb})',flush=True)
src_=open('F:/Lopside/ztf/multi.py',encoding='utf8').read().split("pickle.dump(dict(out=out")[0]; mark="T=lambda k,el:"; assert src_.count(mark)==1
def simly(ph0,S,O,w,blk,tt,X,ly):
    ph=ph0+2*np.pi*(v0[0]+v0[1]*tt); c,s=np.cos(ph),np.sin(ph); B=lambda V:np.ascontiguousarray(np.c_[c*V[:,0]+s*V[:,1],-s*V[:,0]+c*V[:,1],V[:,2]]); R=shape(NM); ce,n=mesh(R); m=np.log(np.maximum(light(R,ce,n,B(S),B(O),R.max()*1.001),1e-9)); g=np.random.default_rng(7); e=np.array([1/w[i]*max(1,np.sqrt((r0[blk==blk[i]]**2).mean())) for i in range(len(w))]); sw=[2.5*np.log10(np.exp(np.ptp(np.percentile(m[blk==b],[2,98])))) for b in np.unique(blk)]; print('  ',NM,'swing in mag',np.round(sw,2),flush=True); return m+g.normal(size=len(m))*e
os.environ['SCAN']='1'; R_=[]
for NM in SHP:
    t1=time.time(); ns0=dict(simly=simly,__name__='x'); sys.argv=['multi.py',str(N0),'touch,'+AS0,*LC0]; import io,contextlib; buf=io.StringIO()
    code=src_.replace(mark,"ly=simly(ph0,S,O,w,blk,tt,X,ly); "+mark)
    with contextlib.redirect_stdout(buf): exec(code,ns0)
    o=ns0['out']; ap=min((k for k in o if k not in('one','touch')),key=lambda k:o[k][0]); R_.append((NM,o['one'][1][0],o['touch'][0],o[ap][0],ap)); print(f'  {N0} {NM:9s} one {R_[-1][1]:.0f} touching {R_[-1][2]:.0f} apart {R_[-1][3]:.0f} (at {ap}, ratio {o[ap][1][0]:.2f}) of {len(ns0["ly"])} | {buf.getvalue().splitlines()[0].strip() if NM in buf.getvalue() else ""} {[l.strip() for l in buf.getvalue().splitlines() if "swing" in l]} {time.time()-t1:.0f} s',flush=True)
pickle.dump(R_,open(f'F:/Lopside/ztf/lumpy_{N0}_{SHP[0]}.pkl','wb'))
