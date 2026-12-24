import sys; sys.path.insert(0,'F:/Lopside/referee2'); from convex import *; from scipy.optimize import minimize
t=time.time(); n_=int(sys.argv[1]); P0=float(sys.argv[3]); secs=[int(v) for v in sys.argv[4].split(',')]; lab='%d s%s'%(n_,sys.argv[4]); fl={int(a.split(':')[0]):float(a.split(':')[1]) for a in sys.argv[5].split(',')}
d=Data(n_,floor=fl,ztf=False,secs=secs); m0=d.m.copy(); R=[]; gs=np.unique(d.g); al=np.array([d.al[d.g==s].mean() for s in gs])
def f(x):
    sl=sum((d.g==s)*x[4+i]*.01*(d.al-al[i]) for i,s in enumerate(gs)); d.m=m0-sl
    try: chi,g,r,kk=solve(d,x[0],np.clip(x[1],-90,90),P0+x[2]*.01,abs(x[3])*.1,it=3)
    except Exception: return 1e6
    f.r=(r,kk); return chi
z=np.zeros(4+len(gs))
for v in sph(900 if len(sys.argv)<3 else int(sys.argv[2])):
    x=z.copy(); x[:2]=np.degrees(np.arctan2(v[1],v[0]))%360,np.degrees(np.arcsin(v[2])); R.append((f(x),tuple(x)))
R.sort(); print(lab,'best poles',[(round(a),round(b[0]),round(b[1])) for a,b in R[:6]],'%.0f s'%(time.time()-t),flush=True)
B=[]
use=[]; 
for a,b in R:
    if all(np.hypot((b[0]-u[0]+180)%360-180,b[1]-u[1])>15 for u in use): use.append(b)
    if len(use)==4: break
for b in use:
    S=np.vstack([np.array(b)]+[np.array(b)+np.eye(len(b))[i]*[5,5,.3,.3,1,1,1,1][i] for i in range(len(b))]); r=minimize(f,np.array(b),method='Nelder-Mead',options=dict(initial_simplex=S,maxfev=450,xatol=.02,fatol=1)); f(r.x); B.append((r.fun,r.x)); print('  refined',round(r.fun),'n',len(d.m),r.x.round(2),{int(s):round(float(f.r[0][d.g==s].std()),4) for s in gs},'KKT %.1g'%f.r[1][0],'%.0f s'%(time.time()-t),flush=True)
