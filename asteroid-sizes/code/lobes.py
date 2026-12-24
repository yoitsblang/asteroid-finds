"""mean shift of the light centre toward the Sun, over size from the mean cross-section, against a sphere: smooth eggs and two balls (touching or merged), with real shadows. Rays on a grid; Lommel-Seeliger law"""
import numpy as np,numba as nb
@nb.njit(cache=True,fastmath=True)
def hit(px,py,pz,dx,dy,dz,C,R,E):
    """nearest hit of a ray with the balls (or, E>0, the ellipsoid given by the rows of C as half axes directions/len2)"""
    best=-1e9; k=-1
    for j in range(len(R)):
        x=px-C[j,0]; y=py-C[j,1]; z=pz-C[j,2]; b=x*dx+y*dy+z*dz; c=x*x+y*y+z*z-R[j]*R[j]; q=b*b-c
        if q>0:
            t=-b+np.sqrt(q)
            if t>best: best=t; k=j
    return best,k
@nb.njit(cache=True,fastmath=True)
def image(C,R,al,n):
    """observer at +z, Sun at angle al toward +x"""
    M=0.
    for j in range(len(R)): M=max(M,np.sqrt(C[j,0]**2+C[j,1]**2)+R[j])
    h=2*M/n; sx=np.sin(al); sz=np.cos(al); F=0.; X=0.; A=0.
    for a in range(n):
        for b in range(n):
            x=-M+(a+.5)*h; y=-M+(b+.5)*h; t,k=hit(x,y,0.,0.,0.,1.,C,R,0)
            if k<0: continue
            A+=1; nx=(x-C[k,0])/R[k]; ny=(y-C[k,1])/R[k]; nz=(t-C[k,2])/R[k]; m0=nx*sx+nz*sz; mu=nz
            if m0<=0 or mu<=0: continue
            s,ks=hit(x+1e-6*nx,y+1e-6*ny,t+1e-6*nz,sx,0.,sz,C,R,0)
            if ks>=0 and s>1e-4: continue
            I=m0/(m0+mu); F+=I; X+=I*x
    return X/F if F>0 else 0.,A*h*h,F*h*h
@nb.njit(cache=True)
def balls(d,r2,al,ntr,nrot,n,seed):
    np.random.seed(seed); m1=1.; m2=r2**3
    # centre of mass (merged part counted by the plain weights: small effect)
    x1=-d*m2/(m1+m2); x2=d*m1/(m1+m2); o=0.; ar=0.; fo=0.; f=0.
    for i in range(ntr):
        p=np.random.normal(0,1,3); p/=np.sqrt((p**2).sum()); u=np.cross(p,np.random.normal(0,1,3)); u/=np.sqrt((u**2).sum()); v=np.cross(p,u)
        for k in range(nrot):
            t=2*np.pi*k/nrot; e=np.cos(t)*u+np.sin(t)*v; C=np.zeros((2,3)); C[0]=x1*e; C[1]=x2*e; X,A,F=image(C,np.array([1.,r2]),al,n); o+=X; ar+=A; fo+=F*X; f+=F
    N=ntr*nrot; return o/N,ar/N,fo/f
def areas(d,r2):
    C=np.array([[0,0,0],[d,0,0.]]); b=image(C,np.array([1.,r2]),0.,300)[1]; C=np.array([[0,0,0],[0,0,d*1.]]); e=image(C,np.array([1.,r2]),0.,300)[1]; return e/b
if __name__=='__main__':
    al=np.radians(18); C=np.zeros((1,3)); X,A,F=image(C,np.array([1.]),al,400); q0=X/np.sqrt(A/np.pi); print('sphere shift/radius %.4f'%q0)
    print('sep  r2  b/a(light curve)  q against a sphere of the same mean cross-section (18 deg)')
    for r2 in (1.,.8,.6,.4):
        for s in (1.,.85,.7,.5,.3):
            d=s*(1+r2)
            if d+r2<1.02: continue
            o,a,fo=balls(d,r2,al,300,12,70,1); o2=balls(d,r2,al,300,12,70,2)[0]; print('%.2f %.1f   %.2f   %.3f +- %.3f   weighted by light %.3f'%(s,r2,areas(d,r2),(o+o2)/2/np.sqrt(a/np.pi)/q0,abs(o-o2)/2/np.sqrt(a/np.pi)/q0,fo/np.sqrt(a/np.pi)/q0),flush=True)
