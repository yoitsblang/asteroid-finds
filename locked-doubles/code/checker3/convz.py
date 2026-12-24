"""any convex body with any facet areas, TESS + ZTF; free per group scale; phase slope terms outside; poles scanned over the sphere"""
import sys; sys.path.insert(0,'F:/Lopside/referee3'); from convex import *; from obj import CFG,rob,_c3,_p3; from scipy.optimize import minimize; import convex
convex.N=sph(500)
n=int(sys.argv[1]); tm=float(sys.argv[2]); P=_c3.P[n]; poles=[tuple(float(v) for v in h[1].split()[:2]) for h in _p3.load(open('F:/Lopside/referee3/axes.pkl','rb'))[n].values()]; fl={13:.015,44:.03,92:.015,37:.02,21:.02,90:.02,56:.02,45:.02,47:.012,61:.015}; d=Data(n,floor=fl); 
if n==49938:
    k=d.g!=45
    for a in('t','m','e','al','E','S','g','good'): setattr(d,a,getattr(d,a)[k])
    d.B=d.B[k]; d.B=d.B[:,np.abs(d.B).sum(0)>0]
t=time.time(); m0=d.m.copy(); gs=np.unique(d.g); ts=[s for s in gs if s<1000]; al={s:d.al[d.g==s].mean() for s in ts}; Zk=d.g>=1000; 
# start: phase curve of ZTF from the two-body fit
x2=pickle.load(open(f'F:/Lopside/referee3/obj_{n}.pkl','rb'))['two'][0][1]; r,c=d.lin(mags(d,*two(x2),*x2[:4],x2[4],Q0),True); col=d.B.shape[1]; nb=col-6; sl0=np.mean([c[nb+1],c[nb+4]]); ex0=np.mean([c[nb+2],c[nb+5]]); print('ZTF phase curve start slope/20deg %.2f surge %.2f'%(sl0,ex0)); m0=np.where(Zk,m0-np.median(m0[Zk]),m0)
def f(x,full=False):
    s_=np.zeros(len(m0)); s_[Zk]=x[3]*d.al[Zk]/20+x[4]*np.exp(-d.al[Zk]/3)
    for i,s in enumerate(ts): s_+= (d.g==s)*x[5+i]*.01*(d.al-al[s])
    d.m=m0-s_
    try: chi,g,r,kk=solve(d,x[0],np.clip(x[1],-90,90),P*(1+x[2]*1e-4),abs(x[-1])*.1,it=3)
    except Exception: return 1e6
    f.r=r; f.k=kk; return rob(d,r)
z=np.r_[0,0,0,sl0,ex0,np.zeros(len(ts)),0]; R=[]
for v in sph(int(sys.argv[3])):
    x=z.copy(); x[:2]=np.degrees(np.arctan2(v[1],v[0]))%360,np.degrees(np.arcsin(v[2])); R.append((f(x),tuple(x)))
for l,b in poles: x=z.copy(); x[:2]=l,b; R.append((f(x),tuple(x)))
R.sort(); print(n,'best poles',[(round(a),round(b[0]),round(b[1])) for a,b in R[:6]],'%.0f s'%(time.time()-t),flush=True)
use=[]
for a,b in R:
    if all(np.hypot((b[0]-u[0]+180)%360-180,b[1]-u[1])>18 for u in use): use.append(b)
    if len(use)==3: break
for b in use:
    b=np.array(b); st=np.r_[5,4,.5,.1,.05,np.full(len(ts),1.),.5]; S=np.vstack([b]+[b+np.eye(len(b))[i]*st[i] for i in range(len(b))]); r=minimize(f,b,method='Nelder-Mead',options=dict(initial_simplex=S,maxfev=350,xatol=.02,fatol=1)); f(r.x); print('  CONVEX refined robust',round(r.fun),'n',len(d.m),r.x.round(2).tolist(),{int(s):round(float(f.r[d.g==s].std()),4) for s in gs},'KKT %.1g'%f.k[0],'%.0f s'%(time.time()-t),flush=True)
    if time.time()-t>tm: break
