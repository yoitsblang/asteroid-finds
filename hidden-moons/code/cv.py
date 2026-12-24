"""test C: five-fold prediction of left-out visits"""
from circ import *
def cv(r,D,P,seed=0,K=5):
    s=sig(r,D); A=r[:,8:15]/s[:,None]; A=A/np.sqrt((A**2).sum(0)); y=r[:,7]/s; V=r[:,19:22]*(r[:,4]/s)[:,None]; t=r[:,1]-r[:,1].mean(); g=np.cumsum(np.r_[0,np.diff(r[:,1])>3]); ng=g[-1]+1; pr=np.random.default_rng(seed).permutation(ng)%K; e0=np.zeros(len(y)); e1=np.zeros(len(y)); T=np.ptp(t); far=np.zeros(len(y),bool)
    for k in range(K):
        w=pr[g]!=k; Q,Rm=np.linalg.qr(A[w]); yy=y[w]-Q@(Q.T@y[w]); F=np.arange(1/P-1.2/T,1/P+1.2/T,1/(5*T)); q,b=cscan(t[w],Q,yy,V[w],F,E1,E2); j=q.argmax(); d,f,n,rad,er,res=cfit(t[w],Q,yy,V[w],F[j],PN[b[j]]); h=np.array([0,0,1.]) if abs(n[2])<.9 else np.array([1.,0,0]); a1=np.cross(h,n); a1/=np.linalg.norm(a1); b1=np.cross(n,a1); c,ss=np.cos(2*np.pi*f*t),np.sin(2*np.pi*f*t); X=np.c_[V@a1*c+V@b1*ss,V@b1*c-V@a1*ss]
        x0=np.linalg.lstsq(A[w],y[w],rcond=1e-10)[0]; x1=np.linalg.lstsq(np.c_[A,X][w],y[w],rcond=1e-10)[0]; v=~w; e0[v]=y[v]-A[v]@x0; e1[v]=y[v]-np.c_[A,X][v]@x1; C=np.linalg.pinv(A[w].T@A[w]); far[v]=np.einsum('ij,jk,ik->i',A[v],C,A[v])>1.
    m=~far; return m.sum(),np.mean(np.minimum(e0[m]**2,100)),np.mean(np.minimum(e1[m]**2,100)),np.median(abs(e0[m])),np.median(abs(e1[m]))
