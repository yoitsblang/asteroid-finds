"""touching/overlapping ellipsoids, many starts; also convex single ellipsoid"""
import sys; sys.path.insert(0,'F:/Lopside/referee2'); from fit import *; import time
d=Data(1365,ztf=False); P=31.466; rng=np.random.default_rng(int(sys.argv[1])); t0=time.time(); res=[]
lo=[0,-90,31.35,-400,0,.15,0]+[.01]*4+[-60,-60]; hi=[720,90,31.58,800,.6,.85,1.]+[1.2]*4+[60,60]
j=0
while time.time()-t0<float(sys.argv[2]):
    l,b=((325,58),(152,48))[j%2]; j+=1; l+=rng.normal()*8; b+=rng.normal()*8; bb=np.exp(rng.uniform(np.log(.05),np.log(.5),4)); f=rng.uniform(.3,.7); best=None
    for ph in range(0,360,12):
        x=np.array([l,b,P,ph,.1,f,.02,*bb,0,0]); v=np.sum(np.minimum(abs(resid(x,d,contact)),8)**2)
        if best is None or v<best[0]: best=(v,x)
    r=run(d,contact,best[1],lo,hi,nfev=45); s,_=report(d,r.x,contact); res.append((r.cost,r.x)); print(round(2*r.cost),s,r.x.round(3).tolist(),flush=True)
res.sort(key=lambda q:q[0]); pickle.dump(res,open(f'F:/Lopside/referee2/t2_{sys.argv[1]}.pkl','wb')); print('BEST',2*res[0][0])
