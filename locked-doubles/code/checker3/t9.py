"""ONE connected body: two free lobes + three free connecting pieces, waist half width >= h x separation, must turn about its short axis (Izz >= Iyy). TESS+ZTF. compared with two apart bodies under the same inertia rule. usage t9.py n seconds"""
import sys; sys.path.insert(0,'F:/Lopside/referee3'); from obj import *; from sfit import thin
n,tm=int(sys.argv[1]),float(sys.argv[2]); P,poles,fl=CFG[n]; d=Data(n,floor=fl); 
if n==1365: thin(d)
if n==49938: d.good&=(d.g!=45)
rng=np.random.default_rng(5); t0=time.time()
def mk(h):
    def sh(x):
        C,A,R=two(x)
        if h is None: return C,A,R
        y=x[13:16]; return np.vstack([C,[[-.25,y[0],0],[0,y[1],0],[.25,y[2],0]]]),np.vstack([A,np.column_stack([[.24]*3,h+np.abs(x[16:19]),h+np.abs(x[19:22])])]),np.r_[R,0,0,0]
    return sh
def pen(C,A,R):
    V=A.prod(1); y0=(V*C[:,1]).sum()/V.sum(); y2=(C[:,1]-y0)**2+((A[:,0]*np.sin(R))**2+(A[:,1]*np.cos(R))**2)/5; z2=A[:,2]**2/5; k=(V*(y2-z2)).sum()/(V*(y2+z2)).sum(); return 60*max(0,-k)
def resid2(x,d,sh,Q=Q0): s=sh(x); return np.r_[resid(x,d,sh),pen(*s)]
fit.resid=resid2
sc=np.array([3,3,.002,3,.1]+[.03]*6+[4,4]+[.03]*3+[.02]*6); lo=np.array([0,-90,P*.997,-400,0]+[.03]*6+[-89,-89]+[-.15]*3+[0]*6); hi=np.array([720,90,P*1.003,800,.6]+[.7]*6+[89,89]+[.15]*3+[.4]*6)
def go(x0,h,nf=20):
    k=13 if h is None else 22; x0=np.clip(x0[:k],lo[:k]+1e-6,hi[:k]-1e-6); sh=mk(h); return least_squares(resid2,x0,args=(d,sh),bounds=(lo[:k],hi[:k]),x_scale=sc[:k],loss='soft_l1',f_scale=3.,max_nfev=nf,jac=lambda x,dd,s:fit.num(x,dd,s,sc,lo,hi))
S=[]
for l,b in poles[:2]:
    for e in ([.2,.13,.12,.17,.12,.11,0,0],[.35,.15,.12,.3,.15,.12,0,0]): S.append(scan(d,l,b,P,two,e))
try: S+= [v[1][:13] for v in sorted([v for k,v in pickle.load(open(f'F:/Lopside/referee3/prof_{n}.pkl','rb')).items()],key=lambda q:q[0])[:2]]
except Exception: pass
best={}; it=0
def show(h,r,tag):
    s,rr=report(d,r.x,mk(h)); C,A,R=mk(h)(r.x); w=np.sqrt(np.abs(A[0,1:].prod()*A[1,1:].prod())**.5); print(tag,'waist',h,'robust %.0f'%rob(d,rr),' '.join(s.split()[3:]),'inertia pen %.1f'%pen(C,A,R),'waist/lobe half width %.2f'%((h or 0)/w),r.x.round(3).tolist(),'%.0f s'%(time.time()-t0),flush=True)
while time.time()-t0<tm:
    for j,x in enumerate(S):
        y=None
        for h in (None,.02,.04,.06,.08,.1):
            if it==0: y=np.r_[x,0,0,0,np.full(6,.006)] if y is None else (np.r_[y,0,0,0,np.full(6,.006)] if len(y)==13 else y)
            else:
                b=best[h][1]; y=b+rng.normal(size=len(b))*sc[:len(b)]*2
            r=go(y,h,18); y=r.x.copy(); 
            if len(y)>13: y[16:]=np.maximum(y[16:]-.012,.003)
            if h not in best or r.cost<best[h][0]-.5: best[h]=(r.cost,r.x); show(h,r,f'{n} it{it} s{j}'); pickle.dump(best,open(f'F:/Lopside/referee3/t9_{n}.pkl','wb'))
            if time.time()-t0>tm: break
        if time.time()-t0>tm: break
    it+=1
print('SUMMARY',{h:round(2*v[0]) for h,v in best.items()})
