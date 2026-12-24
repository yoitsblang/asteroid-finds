"""all asteroids together: light-centre curve q(phase) as fraction of Lambert x table size, disc-width law 1/(1+(theta/w)^2) with theta of each passage, constant bias along the scan by brightness, S90; orbit of every asteroid free"""
from noise import *
from sizes import nm
import sys
Z=np.load('S.npy'); Z=Z[np.isfinite(Z[:,11+2])]
def build(sel,EP,EG):
    """per asteroid: orbit-projected blocks; returns list of (y, B0(S-part per bin), theta, B90, Bconst, id)"""
    L=[]
    for z in Z[sel]:
        n,D,f2,G,a=int(z[0]),z[13],z[10],z[11],z[12]; r=X[n]; r=r[r[:,16]>0]; s=np.sqrt(var(r,nm(D),D)*max(f2,1)); A=r[:,8:14]/s[:,None]; q,_=np.linalg.qr(A/np.sqrt((A**2).sum(0))); g=np.digitize(np.degrees(r[:,5]),EP)-1; L.append((r,s,q,g,D,np.digitize(G,EG)-1,n))
    return L
def solve(L,w,EP,EG,use90=True,const=True,keep=None):
    m=len(EP)-1; mg=len(EG)-1 if const else 0; K=m+mg+(1 if use90 else 0); N=np.zeros((K,K)); Y=np.zeros(K); c0=0.; out=[]
    for i,(r,s,q,g,D,gb,n) in enumerate(L):
        th=D*r[:,4]; sc=D/(1+(th/w)**2); B=np.zeros((len(r),K)); j=np.nonzero((g>=0)&(g<m))[0]; B[j,g[j]]=r[j,14]*sc[j]
        if const and 0<=gb<mg: B[:,m+gb]=1.
        if use90: B[:,-1]=r[:,15]*sc
        B/=s[:,None]; y=r[:,7]/s; y=y-q@(q.T@y); B=B-q@(q.T@B)
        if keep is not None: B=B[keep[i]]; y=y[keep[i]]
        N+=B.T@B; Y+=B.T@y; c0+=y@y; out.append((B,y))
    N[np.diag_indices(K)]+=1e-9; C=np.linalg.inv(N); x=C@Y; return x,np.sqrt(np.diag(C)),c0-Y@x,out
def clean(L,w,EP,EG):
    x,_,_,o=solve(L,w,EP,EG); return [abs(y-B@x)<4 for B,y in o]
if __name__=='__main__':
    X=load(); EP=[4,13,15,17,19,21,23,26,33]; EG=[6,12,13,14,15,16,17,20]; D=Z[:,13]; a=Z[:,12]; al=Z[:,15]; b=(D<1000)&(a<3.6)&(D>=20)
    L=build(b,EP,EG); k=clean(L,116.,EP,EG); print(len(L),'asteroids'); W=[70,85,100,115,130,150,180,230,300]; c=[solve(L,w,EP,EG,keep=k)[2] for w in W]; print('chi2 against w:',' '.join('%d:%.0f'%(w,q-min(c)) for w,q in zip(W,c))); p=np.polyfit(1/np.array(W)**2,c,2); u=-p[1]/2/p[0]; w=u**-.5; print('best w %.0f mas (+- %.0f)'%(w,w**3/2/np.sqrt(p[0])))
    for nme,(u9,co) in (('S90 and constant',(True,True)),('constant only',(False,True)),('S90 only',(True,False)),('neither',(False,False))):
        x,e,c2,_=solve(L,w,EP,EG,u9,co,k); m=len(EP)-1; print('%-17s chi2 %.0f'%(nme,c2)); print('   q:',' '.join('%d-%d %.3f+-%.3f'%(EP[i],EP[i+1],x[i],e[i]) for i in range(m)))
        if co: print('   constant along scan (mas) by G:',' '.join('%d-%d %+.3f+-%.3f'%(EG[i],EG[i+1],x[m+i],e[m+i]) for i in range(len(EG)-1)))
        if u9: print('   S90/D %+.4f+-%.4f'%(x[-1],e[-1]))
