"""q in cells of phase and disc width (no width law): is the fall with phase real?"""
from curve import *
X=load(); D=Z[:,13]; a=Z[:,12]; b=(D<1000)&(a<3.6)&(D>=12); EP=[4,14,17,20,23,33]; ET=[0,7,10,14,20,30,45,200]; mp,mt=len(EP)-1,len(ET)-1
K=mp*mt+1; N=np.zeros((K,K)); Y=np.zeros(K); cnt=np.zeros(K)
import curve; curve.X=X
for r,s,q,g,D_,gb,n in build(b,EP,[0,30]):
    th=D_*r[:,4]; t=np.digitize(th,ET)-1; B=np.zeros((len(r),K)); j=np.nonzero((g>=0)&(g<mp)&(t<mt))[0]; B[j,g[j]*mt+t[j]]=r[j,14]*D_; B[:,-1]=1.; B/=s[:,None]; y=r[:,7]/s; y=y-q@(q.T@y); B=B-q@(q.T@B); k=abs(y)<5; N+=B[k].T@B[k]; Y+=B[k].T@y[k]; np.add.at(cnt,g[j]*mt+t[j],1)
use=cnt>60; use[-1]=True; C=np.linalg.inv(N[np.ix_(use,use)]); x=np.full(K,np.nan); e=x.copy(); x[use]=C@Y[use]; e[use]=np.sqrt(np.diag(C))
print('rows: phase; columns: disc width in mas'); print('            '+' '.join('%14s'%('%d-%d'%(ET[i],ET[i+1])) for i in range(mt)))
for i in range(mp): print('%2d-%2d deg   '%(EP[i],EP[i+1]),' '.join('%.3f+-%.3f '%(x[i*mt+j],e[i*mt+j]) if use[i*mt+j] else '       -      ' for j in range(mt)))
