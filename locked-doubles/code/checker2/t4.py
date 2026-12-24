"""barbell: two lobes joined by a neck (ellipsoid from centre to centre) of fixed half width h x separation; everything else free"""
import sys; sys.path.insert(0,'F:/Lopside/referee2'); from fit import *; import fit
d=Data(1365,ztf=False); base=pickle.load(open('F:/Lopside/referee2/t1.pkl','rb')); lo=[0,-90,31.35,-400,0]+[.02]*6+[-60,-60]; hi=[720,90,31.58,800,.6]+[.6]*6+[60,60]; out={}
for i in (0,1):
    y=base[i][1].copy()
    for h in (.0005,.005,.01,.015,.02,.03,.04,.06,.08,.1,.12):
        def sh(x): C,A,R=two(x); return np.vstack([C,[[0,0,0]]]),np.vstack([A,[[.5,h,h]]]),np.r_[R,0.]
        r=run(d,sh,y,lo,hi,nfev=30); y=r.x; s,_=report(d,r.x,sh); out[(i,h)]=(r.cost,r.x); print(i,h,round(2*r.cost),s,r.x.round(3).tolist(),flush=True)
pickle.dump(out,open('F:/Lopside/referee2/t4.pkl','wb'))
