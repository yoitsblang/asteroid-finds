"""Same asteroid, ATLAS night against Rubin night less than 1.5 days apart: orbit errors cancel."""
from lag3 import *
S=load(); r=S['X05']; ER,PR,ZR,ar,yr_=nightly(r,PMB,'X05'); D={}
for i in range(len(ar)): D.setdefault(ar[i],[]).append(i)
X=[];Y=[];A=[];G=[]
for s in ('T05','T08','M22','W68','R17'):
    v=S[s]; y=2000+(v[:,1]-2451545)/365.25; v=v[(y>2025.2)&(y<2026)&(v[:,8]==2)]; E,P,Z,a,y=nightly(v,PMB,s)
    for i in range(len(a)):
        for j in D.get(a[i],[]):
            if abs(y[i]-yr_[j])*365.25<1.5:
                for c in (0,1): X.append(P[c][i]); Y.append(E[c][i]-ER[c][j]); A.append(a[i]); G.append(c)
X,Y,A,G=map(np.array,(X,Y,A,G)); u,ix=np.unique(A,return_inverse=True); g=abs(Y-np.median(Y))<500; f=lambda w:(w*X*Y)[g].sum()/(w*X*X)[g].sum(); b=[f(np.bincount(rng.integers(0,len(u),len(u)),minlength=len(u))[ix].astype(float)) for _ in range(500)]
print('pairs of nights',len(X)//2,'asteroids',len(u),'| ATLAS minus Rubin = - motion x %.1f +- %.1f years (no constant); RA %.1f, Dec %.1f'%(-f(np.ones(len(X))),np.std(b),-(X*Y)[g&(G==0)].sum()/(X*X)[g&(G==0)].sum(),-(X*Y)[g&(G==1)].sum()/(X*X)[g&(G==1)].sum()))
