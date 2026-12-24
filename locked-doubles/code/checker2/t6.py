"""reference with TESS+ZTF, same points and loss as the star fits: two separate ellipsoids; touching ellipsoids"""
import sys; sys.path.insert(0,'F:/Lopside/referee2'); from sfit import *
d=thin(Data(1365,ztf=True)); base=pickle.load(open('F:/Lopside/referee2/t1.pkl','rb')); T3=pickle.load(open('F:/Lopside/referee2/t3.pkl','rb')); T4=pickle.load(open('F:/Lopside/referee2/t4.pkl','rb'))
lo=[0,-90,31.35,-400,0]+[.02]*6+[-60,-60]; hi=[720,90,31.58,800,.6]+[.6]*6+[60,60]
import fit
def rob(r): r=r/d.e; return np.sum(np.where(abs(r)<3,r**2,6*abs(r)-9))
for i in (0,1):
    for h in (None,.02,.06,.12):
        sh=two if h is None else (lambda x: (np.vstack([two(x)[0],[[0,0,0]]]),np.vstack([two(x)[1],[[.5,h,h]]]),np.r_[two(x)[2],0.]))
        r=run(d,sh,base[i][1] if h is None else T4[(i,h)][1],lo,hi,nfev=30); s,rr=report(d,r.x,sh); print(i,'neck',h,'robust %.0f'%rob(rr),s,r.x.round(3).tolist(),flush=True)
        if h is None: pickle.dump(r.x,open(f'F:/Lopside/referee2/two_ztf_{i}.pkl','wb')); 
