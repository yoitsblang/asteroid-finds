import sys; sys.path.insert(0,'F:/Lopside/referee2'); from fit import *; import fit,time
d=Data(49938,ztf=True); t0=time.time(); print({int(g):int((d.g==g).sum()) for g in np.unique(d.g)})
lo=[0,-90,25.0,-400,0]+[.02]*6+[-60,-60]; hi=[720,90,25.2,800,.6]+[.6]*6+[60,60]
def scan(l,b,sh,rest,P=25.105):
    best=None
    for ph in range(0,360,8):
        x=np.r_[l,b,P,ph,.1,rest]; v=np.sum(np.minimum(abs(resid(x,d,sh)),6)**2)
        if best is None or v<best[0]: best=(v,x)
    return best
R=[]
for l,b in ((92,-62),(272,-62),(92,-40),(300,-50),(272,30),(92,30),(200,-60),(20,-60)):
    v,x=scan(l,b,two,[.2,.13,.12,.2,.13,.12,0,0]); r=run(d,two,x,lo,hi,nfev=25); R.append((r.cost,r.x)); print((l,b),round(v),'->',round(2*r.cost),report(d,r.x,two)[0],r.x.round(3).tolist(),'%.0f s'%(time.time()-t0),flush=True)
R.sort(key=lambda q:q[0]); pickle.dump(R,open('F:/Lopside/referee2/k1.pkl','wb'))
