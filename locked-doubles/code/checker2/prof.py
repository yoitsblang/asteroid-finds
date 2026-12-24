"""physical pair: a>=b>=c for both, size ratio q (volume radius) fixed; both choices of which is the larger. gives chi2, light-centre offset, density"""
import sys; sys.path.insert(0,'F:/Lopside/referee2'); from obj import *; import gaia
def ph(q):
    def sh(x):
        a1,B1,G1,B2,G2,p1,p2=x[5:12]; V=a1**3*B1*B1*G1; a2=(q**3*V/(B2*B2*G2))**(1/3); return np.array([[-.5,0,0],[.5,0,0]]),np.array([[a1,a1*B1,a1*B1*G1],[a2,a2*B2,a2*B2*G2]]),np.radians([p1,p2])
    return sh
def full(x,q): C,A,R=ph(q)(x); return np.r_[x[:5],A[0],A[1],np.degrees(R)]
if __name__=='__main__':
    n=int(sys.argv[1]); P,poles,fl=CFG[n]; d=Data(n,floor=fl); 
    if n==49938: d.good&=(d.g!=45)
    if n==1365:
        from sfit import thin; thin(d)
    lo=[0,-90,P*.997,-400,0]+[.05,.3,.5,.3,.5,-60,-60]; hi=[720,90,P*1.003,800,.6]+[.6,1,1,1,1,60,60]; fit.SC=np.array([3,3,.002,3,.1,.03,.08,.1,.08,.1,4,4]); sc=fit.SC; t0=time.time(); out={}
    def go(x,sh,nf=22): x=np.clip(x,np.array(lo)+1e-6,np.array(hi)-1e-6); return least_squares(resid,x,args=(d,sh),bounds=(lo,hi),x_scale=sc,loss='soft_l1',f_scale=3.,max_nfev=nf,jac=lambda x,dd,s:num(x,dd,s,sc,lo,hi))
    for l,b in poles[:2]:
        s0=scan(d,l,b,P,ph(.95),[.18,.7,.9,.7,.9,0,0]); y0=go(s0,ph(.95)).x
        for turn in (0,180):
            y=y0.copy(); y[3]+=turn; y[3]=(y[3]+360)%720-0 if y[3]<-300 else y[3]
            for q in (1.,.95,.9,.8,.7,.6,.5,.4):
                r=go(y,ph(q)); y=r.x; s,rr=report(d,r.x,ph(q)); X=full(r.x,q); z,Re,_,V=gaia.centre(X); rho=3*np.pi/(6.674e-11*(P*3600)**2)/V.sum(); out[(l,b,turn,q)]=(rob(d,rr),X,z,rho); print((l,b),turn,'q',q,'robust %.0f'%rob(d,rr),' '.join(s.split()[4:]),'| offset %.1f%%'%(100*z),'d/Re %.2f'%(1/Re),'gap %.2f'%(1-X[5]-X[8]),'density %.0f'%rho,X.round(3).tolist(),'%.0f s'%(time.time()-t0),flush=True)
    pickle.dump(out,open(f'F:/Lopside/referee2/prof_{n}.pkl','wb'))
