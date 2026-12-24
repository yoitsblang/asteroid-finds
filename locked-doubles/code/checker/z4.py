"""calibrate ZTF errors on seasons far from edge-on, with three models"""
from z3 import *
for n in (6916,16941):
    m=MOD[n][0]; _,edge,obl=CASES[n]; Z=zset(n,m); es=0 if n==16941 else 2; se=Z['z']['sea']; sg=Z['z']['sigmapsf']; F=pickle.load(open(f'F:/Lopside/referee/tess/{MOD[n][1]}.pkl','rb')); 
    for g in (-1,1.0):
        p=[q for q in F if q[0]==g][0][1].copy(); 
        if g>0: p[1]=g
        L=PF.light(p,[Z],30,None)[0][0]; x,r=zres(Z,L); o=se!=es; k=1-Z['X'].shape[1]/len(r); best=(1e9,)
        for a in np.arange(.2,1.3,.05):
            for f in np.arange(.005,.08,.005):
                s2=(a*sg[o])**2+f*f; l=(np.log(s2)*k+np.minimum(r[o]**2/s2,16)).sum(); best=min(best,(l,a,f))
        print(n,'model g',g,'off-edge seasons: err = hypot(%.2f sig, %.3f)'%best[1:],'rms %.3f'%r[o].std(),'by sig quartile',[(round(float(np.median(sg[o][q])),3),round(float(r[o][q].std()),3)) for q in np.array_split(np.argsort(sg[o]),4)])
