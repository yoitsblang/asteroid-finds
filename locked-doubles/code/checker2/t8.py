"""connected body: two free lobes + three free connecting pieces, waist half width at least h (both in y and z). TESS+ZTF. usage t8.py seed seconds"""
import sys; sys.path.insert(0,'F:/Lopside/referee2'); from sfit import *; import fit
seed,tm=int(sys.argv[1]),float(sys.argv[2]); d=thin(Data(1365,ztf=True)); T4=pickle.load(open('F:/Lopside/referee2/t4.pkl','rb')); rng=np.random.default_rng(seed); t0=time.time()
def mk(h):
    def sh(x):
        C,A,R=two(x); y=x[13:16]; wy=h+np.abs(x[16:19]); wz=h+np.abs(x[19:22]); C2=np.array([[-.25,y[0],0],[0,y[1],0],[.25,y[2],0]]); 
        wy=wy.copy(); wz=wz.copy(); return np.vstack([C,C2]),np.vstack([A,np.column_stack([[.24,.24,.24],wy,wz])]),np.r_[R,0,0,0]
    return sh
lo=[0,-90,31.35,-400,0]+[.02]*6+[-89,-89]+[-.15]*3+[0]*6; hi=[720,90,31.58,800,.6]+[.7]*6+[89,89]+[.15]*3+[.4]*6
sc=np.array([3,3,.002,3,.1]+[.03]*6+[4,4]+[.03]*3+[.02]*6)
def rob(r): r=r/d.e; return np.sum(np.where(abs(r)<3,r**2,6*abs(r)-9))
def go(x0,sh,nf): 
    x0=np.clip(x0,np.array(lo)+1e-6,np.array(hi)-1e-6); return least_squares(resid,x0,args=(d,sh),bounds=(lo,hi),x_scale=sc,loss='soft_l1',f_scale=3.,max_nfev=nf,jac=lambda x,dd,s:num(x,dd,s,sc,lo,hi))
best={}
if __name__=='__main__':
    hs=(.02,.04,.06,.08,.1); it=0
    while time.time()-t0<tm:
        for i in (0,1):
            y=np.r_[T4[(i,.02)][1],0,0,0,np.full(6,.01)] if it==0 else None
            for h in hs:
                if it==0: s0=y
                else:
                    c,s0=best[(i,h)]; s0=s0.copy(); s0=s0+rng.normal(size=len(s0))*sc*np.r_[np.full(13,2.),np.full(9,1.5)]; 
                    if it==1: s0[:13]=T4[(i,.12)][1]
                    if it==2: s0[11:13]=0; 
                r=go(s0,mk(h),25 if it==0 else 18); y=r.x.copy(); y[16:22]=np.maximum(y[16:22]-.01,.004)
                if (i,h) not in best or r.cost<best[(i,h)][0]:
                    best[(i,h)]=(r.cost,r.x); s,rr=report(d,r.x,mk(h)); print(it,(i,h),'robust %.0f'%rob(rr),s,r.x.round(3).tolist(),'%.0f s'%(time.time()-t0),flush=True); pickle.dump(best,open(f'F:/Lopside/referee2/t8_{seed}.pkl','wb'))
        it+=1
