"""TWO APART bodies with the same freedom as the connected one: each body = two overlapping ellipsoids (second one: offset dx,dy, half widths wx=0.7 a, wy, wz). 21 numbers. inertia rule on"""
import sys; sys.path.insert(0,'F:/Lopside/referee2'); sys.argv=[sys.argv[0],sys.argv[1],'0']+sys.argv[2:]; from t9 import *
tm=float(sys.argv[3])
def sh4(x):
    C,A,R=two(x); e=x[13:21]; C2=C+np.array([[e[0]*A[0,0],e[1],0],[e[4]*A[1,0],e[5],0]]); A2=np.array([[.7*A[0,0],abs(e[2]),abs(e[3])],[.7*A[1,0],abs(e[6]),abs(e[7])]]); return np.vstack([C,C2]),np.vstack([A,A2]),np.r_[R,R]
sc4=np.r_[sc[:13],.15,.02,.02,.02,.15,.02,.02,.02]; lo4=np.r_[lo[:13],-.9,-.1,.02,.02,-.9,-.1,.02,.02]; hi4=np.r_[hi[:13],.9,.1,.4,.4,.9,.1,.4,.4]
t0=time.time(); best4=None; it=0; src=[v[1][:13] for v in pickle.load(open(f'F:/Lopside/referee2/t9_{n}.pkl','rb')).values()][:1]+S
while time.time()-t0<tm:
    x=src[it%len(src)]; x=np.r_[x[:13],.2,.0,x[6]*.8,x[7]*.8,-.2,.0,x[9]*.8,x[10]*.8] if it<len(src) else best4[1]+rng.normal(size=21)*sc4*1.5
    x=np.clip(x,lo4+1e-6,hi4-1e-6); r=least_squares(resid2,x,args=(d,sh4),bounds=(lo4,hi4),x_scale=sc4,loss='soft_l1',f_scale=3.,max_nfev=30,jac=lambda x,dd,s:fit.num(x,dd,s,sc4,lo4,hi4))
    if best4 is None or r.cost<best4[0]-.5:
        best4=(r.cost,r.x); s,rr=report(d,r.x,sh4); C,A,R=sh4(r.x); ex=np.sqrt((A[:,0]*np.cos(R))**2+(A[:,1]*np.sin(R))**2); gap=(C[[1,3],0]-ex[[1,3]]).min()-(C[[0,2],0]+ex[[0,2]]).max(); print(n,'APART4 it',it,'robust %.0f'%rob(d,rr),' '.join(s.split()[3:]),'gap/separation %.2f'%gap,'inertia pen %.1f'%pen(C,A,R),r.x.round(3).tolist(),'%.0f s'%(time.time()-t0),flush=True); pickle.dump(best4,open(f'F:/Lopside/referee2/t10_{n}.pkl','wb'))
    it+=1
