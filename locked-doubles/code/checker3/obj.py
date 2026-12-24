import sys; sys.path.insert(0,'F:/Lopside/referee3'); from fit import *; import fit,time
def rob(d,r): r=(r/d.e)[d.good]; return np.sum(np.where(abs(r)<3,r**2,6*abs(r)-9))
import cfg3 as _c3, pickle as _p3
CFG={1722:(29.087,[(280,-60),(110,-66)],{46:.02,45:.05,32:.006}),9670:(22.383,[(248,-20),(64,-43),(248,-45),(64,-15),(68,20),(244,43)],{35:.015,99:.03}),6674:(36.565,[(126,-74),(306,-74),(126,-50),(20,-60),(300,60),(120,60)],{91:.02}),49938:(25.105,[(92,-62),(272,-62),(92,-40),(200,-60)],{68:.02,49:.015,45:.05}),1365:(31.466,[(325,58),(152,48)],{70:.015,71:.012,90:.006,91:.006})}
for _n in _c3.P:
    _a=[tuple(float(v) for v in h[1].split()[:2]) for h in _p3.load(open('F:/Lopside/referee3/axes.pkl','rb'))[_n].values()]; CFG[_n]=(_c3.P[_n],_a+[((_a[0][0]+180)%360,_a[0][1])],{13:.015,44:.03 if _n==9607 else .02,45:.02,92:.015,37:.02,21:.02,90:.02,56:.02,47:.012,61:.015,95:.02})
def bounds(P): return [0,-90,P*.997,-400,0]+[.02]*6+[-60,-60],[720,90,P*1.003,800,.6]+[.7]*6+[60,60]
def scan(d,l,b,P,sh,rest,st=8):
    best=None
    for ph in range(0,360,st):
        x=np.r_[l,b,P,ph,.1,rest]; v=np.sum(np.minimum(abs(resid(x,d,sh)),6)**2)
        if best is None or v<best[0]: best=(v,x)
    return best[1]
def neckh(h): return lambda x: (np.vstack([two(x)[0],[[0,0,0]]]),np.vstack([two(x)[1],[[.5,h,h]]]),np.r_[two(x)[2],0.])
def Gsh(G): return lambda x:(np.array([[-.5,0,0],[.5,0,0]]),np.array([[x[5]/(x[5]+x[8])*G,x[6],x[7]],[x[8]/(x[5]+x[8])*G,x[9],x[10]]]),np.radians([x[11],x[12]]))
if __name__=='__main__':
    n=int(sys.argv[1]); P,poles,fl=CFG[n]; d=Data(n,floor=fl); 
    if n==49938: d.good&=(d.g!=45)
    lo,hi=bounds(P); t0=time.time(); R=[]; print(n,{int(g):int(((d.g==g)&d.good).sum()) for g in np.unique(d.g)})
    for l,b in poles:
        r=run(d,two,scan(d,l,b,P,two,[.2,.13,.12,.16,.11,.1,0,0]),lo,hi,nfev=25); s,rr=report(d,r.x,two); R.append((r.cost,r.x)); print('APART',(l,b),'robust %.0f'%rob(d,rr),s,r.x.round(3).tolist(),'%.0f s'%(time.time()-t0),flush=True)
    R.sort(key=lambda q:q[0]); out=dict(two=R); pickle.dump(out,open(f'F:/Lopside/referee3/obj_{n}.pkl','wb')); x0=R[0][1]
    for lab,mk,vals in (('G',Gsh,(.3,.4,.5,.6,.7,.8,.9,1.)),('G',Gsh,(1.,1.1,1.25)),('NECK',neckh,(.02,.04,.06,.08,.1,.12,.15))):
        y=x0.copy()
        for v in vals:
            c=[run(d,mk(v),y,lo,hi,nfev=20)]
            if lab=='G' and v>=.8:
                for l,b in poles[:2]:
                    for e in ([.5,.1,.1,.5,.1,.1,0,0],[.5,.3,.2,.5,.3,.2,0,0],[.6,.2,.4,.4,.2,.4,0,0]): c.append(run(d,mk(v),scan(d,l,b,P,mk(v),e,15),lo,hi,nfev=15))
            r=min(c,key=lambda q:q.cost); y=r.x; s,rr=report(d,r.x,mk(v)); out[(lab,v)]=(r.cost,r.x); print(lab,v,'robust %.0f'%rob(d,rr),s,r.x.round(3).tolist(),'%.0f s'%(time.time()-t0),flush=True); pickle.dump(out,open(f'F:/Lopside/referee3/obj_{n}.pkl','wb'))
