"""free single concave star-shaped body, L harmonics, started from barbells refitted with TESS+ZTF, waist free"""
import sys; sys.path.insert(0,'F:/Lopside/referee2'); from sfit import *
i,h,L,tm=int(sys.argv[1]),float(sys.argv[2]),int(sys.argv[3]),float(sys.argv[4]); d=thin(Data(1365,ztf=True)); s=SF(d,L); s.reg=s.reg*.5
lo=[0,-90,31.35,-400,0]+[.02]*6+[-60,-60]; hi=[720,90,31.58,800,.6]+[.6]*6+[60,60]; T4=pickle.load(open('F:/Lopside/referee2/t4.pkl','rb'))
sh=lambda x: (np.vstack([two(x)[0],[[0,0,0]]]),np.vstack([two(x)[1],[[.5,h,h]]]),np.r_[two(x)[2],0.])
r=run(d,sh,T4[(i,h)][1],lo,hi,nfev=20); x=r.x; C,A,R=sh(x); ph=np.radians(x[3]); c_,s_=np.cos(ph),np.sin(ph); Z=np.array([[c_,-s_,0],[s_,c_,0],[0,0,1]])
co=shape_coef(s.st,C@Z.T,A,R+ph); x0=np.r_[x[0],x[1],x[2]-31.466,x[4],co[1:]]; tag=f'{i}_{h}_{L}'
print(tag,'ellipsoid barbell',2*r.cost,'as star',s.rep(x0)[0],flush=True)
y,c,hist=s.run(x0,it=60,tmax=tm,verbose=2); 
def waist(y):
    co=np.r_[0,y[4:]]; r=np.exp(s.st.Yc@co); th=np.linspace(0,2*np.pi,721); rr=np.exp(Ylm(np.stack([np.cos(th),np.sin(th),0*th],1),L)@co); return rr
rr=waist(y); print(tag,'END',s.rep(y)[0],y[:4].round(3),'equator radius: max %.3f min %.3f'%(rr.max(),rr.min()),flush=True); pickle.dump((c,y,L),open(f'F:/Lopside/referee2/t7_{tag}.pkl','wb')); s.st.soft/=2; s.st.step/=2; print('  finer ray steps',s.rep(y)[0])
