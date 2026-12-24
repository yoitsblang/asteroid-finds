import numpy as np,numba as nb
@nb.njit(cache=True,fastmath=True)
def lcv(O,S,Ce,A,B,C,N,cl):
    """Ce,A,B,C arrays: centre on x, semi axes. returns light, mean x of the light, mean y"""
    m=len(Ce); L=np.zeros(len(O)); X=np.zeros(len(O)); Y=np.zeros(len(O)); Z=np.zeros(len(O));
    for i in range(len(O)):
        o0,o1,o2=O[i]; s0,s1,s2=S[i]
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
                    w=du*dv*m0*(cl+1/(mu+m0)); L[i]+=w; X[i]+=w*q0; Y[i]+=w*q1; Z[i]+=w*q2
        if L[i]>0: X[i]/=L[i]; Y[i]/=L[i]; Z[i]/=L[i]
    return L,X,Y,Z
