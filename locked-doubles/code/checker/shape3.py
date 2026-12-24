"""own renderer: union of ellipsoids along one line, with covers and shadows; parallel light; Lambert .1 + Lommel-Seeliger"""
import numpy as np,numba as nb,pickle
@nb.njit(cache=True,fastmath=True)
def lc(ph,Oe,Se,Ce,A,B,C,N,cl):
    """Ce,A,B,C arrays: centre on x, semi axes. returns light, mean x of the light, mean y"""
    m=len(Ce); L=np.zeros(len(ph)); X=np.zeros(len(ph)); Y=np.zeros(len(ph));
    for i in range(len(ph)):
        c,s=np.cos(ph[i]),np.sin(ph[i]); o0,o1,o2=c*Oe[0]+s*Oe[1],-s*Oe[0]+c*Oe[1],Oe[2]; s0,s1,s2=c*Se[0]+s*Se[1],-s*Se[0]+c*Se[1],Se[2]
        h=np.sqrt(o0*o0+o1*o1); u0,u1=-o1/h,o0/h; v0,v1,v2=-o2*u1,o2*u0,o0*u1-o1*u0
        for kk in range(m):
            wu=np.sqrt((A[kk]*u0)**2+(B[kk]*u1)**2); wv=np.sqrt((A[kk]*v0)**2+(B[kk]*v1)**2+(C[kk]*v2)**2); cu,cv=Ce[kk]*u0,Ce[kk]*v0; du=2*wu/N; dv=2*wv/N
            for iu in range(N):
                U=cu-wu+(iu+.5)*du
                for iv in range(N):
                    V=cv-wv+(iv+.5)*dv; p0,p1,p2=U*u0+V*v0,U*u1+V*v1,V*v2; best=-1e9; kb=-1
                    for k in range(m):
                        x,y,z=(p0-Ce[k])/A[k],p1/B[k],p2/C[k]; a0,a1,a2=o0/A[k],o1/B[k],o2/C[k]; qa=a0*a0+a1*a1+a2*a2; qb=x*a0+y*a1+z*a2; D=qb*qb-qa*(x*x+y*y+z*z-1)
                        if D>0:
                            t=(-qb+np.sqrt(D))/qa
                            if t>best: best=t; kb=k
                    if kb!=kk: continue
                    q0,q1,q2=p0+best*o0,p1+best*o1,p2+best*o2; n0,n1,n2=(q0-Ce[kb])/A[kb]**2,q1/B[kb]**2,q2/C[kb]**2; r=np.sqrt(n0*n0+n1*n1+n2*n2); mu=(n0*o0+n1*o1+n2*o2)/r; m0=(n0*s0+n1*s1+n2*s2)/r
                    if mu<=1e-6 or m0<=1e-6: continue
                    sh=False
                    for k in range(m):
                        if k==kb: continue
                        x,y,z=(q0-Ce[k])/A[k],q1/B[k],q2/C[k]; a0,a1,a2=s0/A[k],s1/B[k],s2/C[k]; qa=a0*a0+a1*a1+a2*a2; qb=x*a0+y*a1+z*a2; D=qb*qb-qa*(x*x+y*y+z*z-1)
                        if D>0 and -qb+np.sqrt(D)>1e-9: sh=True; break
                    if sh: continue
                    w=du*dv*m0*(cl+1/(mu+m0)); L[i]+=w; X[i]+=w*q0; Y[i]+=w*q1
        if L[i]>0: X[i]/=L[i]; Y[i]/=L[i]
    return L,X,Y
def dirs(latE,latS,dl):
    a,b,d=np.radians([latE,latS,dl]); return np.array([np.cos(a),0,np.sin(a)]),np.array([np.cos(b)*np.cos(d),np.cos(b)*np.sin(d),np.sin(b)])
def pair(k,a,e1,e2,f1,f2):
    """size ratio k (volume radius), distance a in radii of the ball of the same total volume (non overlapping), e=B/A, f=C/B"""
    r1=(1/(1+k**3))**(1/3); r=np.array([r1,k*r1]); e=np.array([e1,e2]); f=np.array([f1,f2]); A=r*(e*e*f)**(-1/3); B=A*e; C=B*f; m1=1/(1+k**3); return np.array([-a*(1-m1),a*m1]),A,B,C
if __name__=='__main__':   # checks: ball brightness; two balls far apart; touching balls; total cover
    O,S=dirs(0,0,0); one=lc(np.array([0.,1.]),O,S,np.array([0.]),np.ones(1),np.ones(1),np.ones(1),200,.1)[0]; print('one ball %.4f, expected pi*(.5+.1*2/3)=%.4f'%(one[0],np.pi*(.5+.2/3)))
    ph=np.linspace(0,2*np.pi,721); 
    for nm,k,a in (('far apart',.7,10.),('touching',.7,None),('equal far',1.,10.)):
        r1=(1/(1+k**3))**(1/3); a=a or r1*(1+k)*1.0001; P=pair(k,a,1,1,1,1); L,X,Y=lc(ph,O,S,*P,120,.1); d=1-L.min()/L.max(); w=np.sum(L<L.max()*.985)/720/2; print('%-9s k %.1f a %.2f: depth %.3f (simple k2/(1+k2)=%.3f), each dip lasts %.3f turns (asin((r1+r2)/a)/pi=%.3f), light centre %.4f of a (k2/(1+k2)-k3/(1+k3)=%.4f)'%(nm,k,a,d,k*k/(1+k*k),w,np.arcsin(min(1,r1*(1+k)/a))/np.pi,X[180]/a,k*k/(1+k*k)-k**3/(1+k**3)))
