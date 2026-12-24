"""a bridge between the two bodies: how thick may it be"""
from pairfit import *
n,m=int(sys.argv[1]),int(sys.argv[2]); _,edge,obl=CASES[n]; sp,h,D=sets(n,m,edge,obl); b=min(pickle.load(open(f'pf_{n}_{m}_b.pkl','rb')),key=lambda z:sum(z[2])); g0=b[1].copy(); 
def lightN(p,rn,N):
    k,g,e1,f1,e2,f2,sh,t1,t2=p; Ce,A,B,C=pair(k,1.,e1,e2,f1,f2); a=g*(A[0]+A[1]); m1=1/(1+k**3); Ce=np.array([-a*(1-m1),a*m1]); mid=Ce.mean(); Ce=np.r_[Ce,mid]; A=np.r_[A,a*.62]; B=np.r_[B,rn]; C=np.r_[C,rn]; c,s=np.cos(sh),np.sin(sh); T=np.array([[c,s,0],[-s,c,0],[0,0,1.]]); x,y=np.radians(t1),np.radians(t2); K,_=np.linalg.qr(np.array([[1,0,y],[0,1,-x],[-y,x,1.]])); K*=np.sign(np.diag(K)); return [lcv(rot(d['O']@K,d['ph'])@T.T,rot(d['S']@K,d['ph'])@T.T,Ce,A,B,C,N,.1)[0] for d in D]
def c2(p,rn,N=16,full=False):
    if not(.3<p[0]<=1 and .3<p[2]<=1.05 and .3<p[4]<=1.05 and .4<p[3]<=1.05 and .4<p[5]<=1.05 and abs(p[7])<25 and abs(p[8])<25 and .9<p[1]<4): return 1e7
    ch=[]
    for d,M in zip(D,lightN(p,rn,N)): w=1/d['e']; X=M[:,None] if d['al'] is None else np.c_[M,M*(d['al']-.3)]; q=np.linalg.lstsq(X*w[:,None],d['y']*w,rcond=None)[0]; ch.append((((d['y']-X@q)*w)**2).sum())
    return ch if full else sum(ch)+(p[7]/8)**2+(p[8]/8)**2
if g0[1]<0 or True: g0[1]=b[3]/1. if False else g0[1]
x0=g0
for rn in (.02,.15,.25,.35,.5):
    r=minimize(c2,x0,args=(rn,),method='Nelder-Mead',options=dict(maxfev=450,initial_simplex=np.r_[[x0],[x0+np.eye(9)[j]*z for j,z in enumerate((-.05,-.2,.06,-.05,.06,-.05,.04,1.5,1.5))]])); ch=c2(r.x,rn,28,True); x0=r.x; print(n,'bridge radius %.2f R: chi2 %.0f (%s) k %.2f'%(rn,sum(ch),' '.join('%.0f'%c for c in ch),r.x[0]),flush=True)
