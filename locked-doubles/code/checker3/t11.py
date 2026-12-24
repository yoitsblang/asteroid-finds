"""APART, each body = ellipsoid + nose pointing to the partner (length free, gap stays open): as many numbers as the connected body"""
import sys; sys.path.insert(0,'F:/Lopside/referee3'); N_=sys.argv[1]; TM=float(sys.argv[2]); sys.argv=[sys.argv[0],N_,'0']; from t9 import *
def sh(x):
    C,A,R=two(x); e=x[13:21]; l1,l2=e[0],e[4]; return np.vstack([C,[[-.5+l1,e[1],0],[.5-l2,e[5],0]]]),np.vstack([A,[[l1,abs(e[2]),abs(e[3])],[l2,abs(e[6]),abs(e[7])]]]),np.r_[R,0,0]
s_=np.r_[sc[:13],.03,.02,.02,.02,.03,.02,.02,.02]; l_=np.r_[lo[:13],.05,-.1,.004,.004,.05,-.1,.004,.004]; h_=np.r_[hi[:13],.225,.1,.4,.4,.225,.1,.4,.4]
B=pickle.load(open(f'F:/Lopside/referee3/t9_{n}.pkl','rb')); src=[B[h][1][:13] for h in B if h in(None,.02,.04)]; best=None; t0=time.time(); it=0
while time.time()-t0<TM:
    x=np.r_[src[it%len(src)],.2,.02,.03,.03,.2,.02,.03,.03] if it<len(src) else (np.r_[src[it%len(src)],.12,0,.08,.08,.12,0,.08,.08] if it<2*len(src) else best[1]+rng.normal(size=21)*s_*1.5); x=np.clip(x,l_+1e-6,h_-1e-6)
    r=least_squares(resid2,x,args=(d,sh),bounds=(l_,h_),x_scale=s_,loss='soft_l1',f_scale=3.,max_nfev=30,jac=lambda x,dd,s:fit.num(x,dd,s,s_,l_,h_)); it+=1
    if best is None or r.cost<best[0]-.5:
        best=(r.cost,r.x); s,rr=report(d,r.x,sh); C,A,R=sh(r.x); ex=np.sqrt((A[:,0]*np.cos(R))**2+(A[:,1]*np.sin(R))**2); gap=min(C[1,0]-ex[1],C[3,0]-ex[3])-max(C[0,0]+ex[0],C[2,0]+ex[2]); print(n,'NOSE it',it,'robust %.0f'%rob(d,rr),' '.join(s.split()[3:]),'open gap/separation %.2f'%gap,'pen %.1f'%pen(C,A,R),r.x.round(3).tolist(),'%.0f s'%(time.time()-t0),flush=True); pickle.dump(best,open(f'F:/Lopside/referee3/t11_{n}.pkl','wb'))
