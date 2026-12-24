import sys; sys.path.insert(0,'F:/Lopside/referee2'); from fit import *; import time
d=Data(1365,ztf=False); P=31.466; res=[]
lo=[0,-90,31.35,-400,0]+[.02]*6+[-60,-60]; hi=[720,90,31.58,800,.6]+[.6]*6+[60,60]
for l,b in ((325,58),(152,48)):
    # phase: scan phi0
    best=None
    for ph in range(0,360,6):
        x=np.array([l,b,P,ph,.1,.2,.13,.12,.2,.13,.12,0,0]); v=np.sum(np.minimum(abs(resid(x,d,two)),8)**2)
        if best is None or v<best[0]: best=(v,x)
    t=time.time(); r=run(d,two,best[1],lo,hi); s,_=report(d,r.x,two); print((l,b),'start',round(best[0]),'cost',round(2*r.cost),'nfev',r.nfev,'%.0f s'%(time.time()-t)); print('  ',s); print('  ',r.x.round(3),flush=True); res.append((r.cost,r.x))
pickle.dump(res,open('F:/Lopside/referee2/t1.pkl','wb'))
