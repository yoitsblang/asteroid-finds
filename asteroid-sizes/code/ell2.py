"""eggs, better statistics: numba, facets; isotropic poles and poles upright on the orbit; shift against a sphere of the same mean cross-section"""
import numpy as np,numba as nb
@nb.njit(cache=True,fastmath=True)
def run(ax,al,ntr,nrot,m,up,seed):
    np.random.seed(seed); g=np.pi*(1+5**.5); o=0.; ar=0.
    for i in range(ntr):
        p=np.random.normal(0,1,3); 
        if up: p[0]*=.35; p[2]*=.35; p[1]=1. if p[1]>0 else -1.
        p/=np.sqrt((p**2).sum()); u=np.cross(p,np.random.normal(0,1,3)); u/=np.sqrt((u**2).sum()); v=np.cross(p,u); t0=np.random.random()*2*np.pi
        for k in range(nrot):
            t=t0+2*np.pi*k/nrot; c,s=np.cos(t),np.sin(t); F=X=A=0.
            for j in range(m):
                z=1-(2*j+1)/m; r=np.sqrt(1-z*z); a0=r*np.cos(g*(j+.5)); a1=r*np.sin(g*(j+.5)); n0=a0/ax[0]; n1=a1/ax[1]; n2=z/ax[2]
                nx=n0*(c*u[0]+s*v[0])+n1*(-s*u[0]+c*v[0])+n2*p[0]; nz=n0*(c*u[2]+s*v[2])+n1*(-s*u[2]+c*v[2])+n2*p[2]
                if nz<=0: continue
                A+=nz; m0=nx*np.sin(al)+nz*np.cos(al)
                if m0<=0: continue
                I=m0/(m0+nz)*nz; X+=I*(a0*ax[0]*(c*u[0]+s*v[0])+a1*ax[1]*(-s*u[0]+c*v[0])+z*ax[2]*p[0]); F+=I
            o+=X/F; ar+=A*4*np.pi/m*ax[0]*ax[1]*ax[2]
    N=ntr*nrot; return o/N/np.sqrt(ar/N/np.pi)
if __name__=='__main__':
    al=np.radians(18); s=run(np.ones(3),al,20,4,6000,False,1); print('sphere %.4f'%s)
    for ba,ca in ((.95,.85),(.85,.75),(.75,.65),(.65,.55),(.55,.45),(.45,.40),(.55,.55),(.45,.30)):
        r=[[run(np.array([1,ba,ca]),al,700,12,3000,up,k)/s for k in (1,2,3)] for up in (False,True)]; print('b/a %.2f c/a %.2f: any pole %.3f+-%.3f, upright poles %.3f+-%.3f'%(ba,ca,np.mean(r[0]),np.std(r[0])/1.4,np.mean(r[1]),np.std(r[1])/1.4),flush=True)
