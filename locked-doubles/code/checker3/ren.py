"""K ellipsoids fixed to one another, seen by observer E, lit by Sun S (both in the body frame), orthographic, exact ray tests for hiding and shadow. Disc quadrature per ellipsoid."""
import numpy as np,numba as nb
def disc(n):
    k=np.arange(n)+.5; r=np.sqrt(k/n); t=np.pi*(1+5**.5)*k; return np.stack([r*np.cos(t),r*np.sin(t)],1)
@nb.njit(cache=True,fastmath=True)
def flux(C,A,Rz,E,S,c,Q,alb):
    """C (K,3) centres, A (K,3) semi-axes, Rz (K,) rotation about z; E,S (N,3); returns N"""
    N=len(E); K=len(C); nq=len(Q); out=np.zeros(N); co=np.cos(Rz); si=np.sin(Rz)
    e=np.zeros((K,3)); s=np.zeros((K,3)); qe=np.zeros(K); qs=np.zeros(K)
    for i in range(N):
        for k in range(K):  # directions in scaled local frame
            x,y,z=E[i]; e[k,0]=(co[k]*x+si[k]*y)/A[k,0]; e[k,1]=(-si[k]*x+co[k]*y)/A[k,1]; e[k,2]=z/A[k,2]
            x,y,z=S[i]; s[k,0]=(co[k]*x+si[k]*y)/A[k,0]; s[k,1]=(-si[k]*x+co[k]*y)/A[k,1]; s[k,2]=z/A[k,2]
            qe[k]=e[k,0]**2+e[k,1]**2+e[k,2]**2; qs[k]=s[k,0]**2+s[k,1]**2+s[k,2]**2
        tot=0.
        for k in range(K):
            if A[k,0]<=0: continue
            # surface points u (unit sphere) facing the observer: disc perpendicular to e[k]
            ne=np.sqrt(qe[k]); h0,h1,h2=e[k,0]/ne,e[k,1]/ne,e[k,2]/ne
            if abs(h2)<.9: a0,a1,a2=-h1,h0,0.
            else: a0,a1,a2=0.,-h2,h1
            na=np.sqrt(a0*a0+a1*a1+a2*a2); a0/=na; a1/=na; a2/=na; b0,b1,b2=h1*a2-h2*a1,h2*a0-h0*a2,h0*a1-h1*a0
            area=np.pi*A[k,0]*A[k,1]*A[k,2]*ne/nq*alb[k]   # projected area of the ellipsoid
            for q in range(nq):
                p,r=Q[q,0],Q[q,1]; w=np.sqrt(max(0.,1-p*p-r*r)); u0=p*a0+r*b0+w*h0; u1=p*a1+r*b1+w*h1; u2=p*a2+r*b2+w*h2
                ns=u0*s[k,0]+u1*s[k,1]+u2*s[k,2]
                if ns<=0: continue
                nn=np.sqrt((u0/A[k,0])**2+(u1/A[k,1])**2+(u2/A[k,2])**2); m0=ns/nn; m=w*ne/nn
                if m<=1e-6: continue
                hid=False
                if K>1:
                    lx,ly,lz=u0*A[k,0],u1*A[k,1],u2*A[k,2]; X=co[k]*lx-si[k]*ly+C[k,0]; Y=si[k]*lx+co[k]*ly+C[k,1]; Z=lz+C[k,2]
                    for j in range(K):
                        if j==k or A[j,0]<=0: continue
                        dx,dy,dz=X-C[j,0],Y-C[j,1],Z-C[j,2]; v0=(co[j]*dx+si[j]*dy)/A[j,0]; v1=(-si[j]*dx+co[j]*dy)/A[j,1]; v2=dz/A[j,2]; cc=v0*v0+v1*v1+v2*v2-1
                        bb=v0*e[j,0]+v1*e[j,1]+v2*e[j,2]; dd=bb*bb-qe[j]*cc
                        if dd>0 and (-bb+np.sqrt(dd))>0 : hid=True; break
                        bb=v0*s[j,0]+v1*s[j,1]+v2*s[j,2]; dd=bb*bb-qs[j]*cc
                        if dd>0 and (-bb+np.sqrt(dd))>0 : hid=True; break
                if hid: continue
                tot+=area*(m0/(m+m0)*(1-c)+c*m0)
        out[i]=tot
    return out
def pole(l,b): l,b=np.radians(l),np.radians(b); return np.array([np.cos(b)*np.cos(l),np.cos(b)*np.sin(l),np.sin(b)])
def body(p,V,phi):
    """ecliptic vectors V into the rotating body frame, spin angle phi (rad)"""
    x=np.cross([0,0,1.],p); x/=np.linalg.norm(x); y=np.cross(p,x); a,b,c=V@x,V@y,V@p; co,si=np.cos(phi),np.sin(phi); return np.stack([co*a+si*b,-si*a+co*b,c],1)
if __name__=='__main__':
    import time; Q=disc(500); E=np.array([[1.,0,0],[0,1,0],[0,0,1],[.6,.8,0]]); one=np.ones(2)
    print('Lambert ball full phase',flux(np.zeros((1,3)),np.ones((1,3)),np.zeros(1),E,E,1.,Q,one),'expect 2pi/3',2*np.pi/3)
    C=np.array([[2.5,0,0],[-2.5,0,0]]); A=np.ones((2,3)); print('two balls',flux(C,A,np.zeros(2),E,E,0.,Q,one)/np.pi*2,'expect 1 2 2 2'); a=np.radians(30); S=np.array([[np.cos(a),np.sin(a),0]]); print('LS phase 30',flux(np.zeros((1,3)),np.ones((1,3)),np.zeros(1),E[:1],S,0.,Q,one)/np.pi*2,'expect',1-np.sin(a/2)*np.tan(a/2)*np.log(1/np.tan(a/4)))
    En=np.random.default_rng(1).normal(size=(900,3)); En/=np.linalg.norm(En,axis=1)[:,None]; t=time.time(); flux(C,A,np.zeros(2),En,En,.1,Q,one); print('900 epochs %.0f ms'%((time.time()-t)*1e3))
