"""equal shape freedom: free convex light WITH and WITHOUT the losses of a separate pair (loss = covered / uncovered light of two ellipsoids)"""
from gn import *
def loss(p,ds,N=24):
    out=[]
    for d in ds: L,L0,_,_=lights(p,d,N); out.append(np.log(np.maximum(L/L0,1e-3)))
    return out
def run(n,m,pf,TL,zt=True):
    sp,h,D,Z,ed=setup(n,m); Bz=blocks(D,Z); B0=blocks(D); ds=[b[0] for b in Bz]; E=pickle.load(open(f'z1_{n}.pkl','rb'))[1]; inn=E[ed]>.1; zs={k:Z[k][ed] for k in ('O','S','ph')}
    def wl(B,l): return [(b[0],b[1]-q,b[2],b[3]) for b,q in zip(B,l)]
    def held(x,G,l): r=onlyzp(Z,ed,mat(zs,G)@x*np.exp(l)); q=(r/Z['em'][ed])**2; return '%.0f of %d, loss points %.0f of %d'%(q.sum(),ed.sum(),q[inn].sum(),inn.sum())
    z0=np.zeros(ed.sum()); s=lambda c:' '.join('%.0f'%v for v in c)+' = %.0f'%sum(c)
    a=fit(B0); b=fit(Bz); print(f'\n{n}/{m} no losses, fitted to TESS+Gaia: {s(a[2])} | ZTF edge-on season foretold {held(a[0],a[4],z0)}\n          no losses, all data: {s(b[2])}',flush=True)
    for nm,B,k_ in (('TESS+Gaia',B0,3),('all data',Bz,4)):
        t0=time.time(); best=(1e9,None); st=[q[1].copy() for q in pickle.load(open(f'F:/Lopside/referee/tess/{pf}.pkl','rb')) if q[0]<0 or q[0]>=2]
        def f(v,n_=250):
            k,g,e1,f1,e2,f2,sh,t1,t2=v
            if not(.15<k<=1 and 1.02<g<4 and .3<e1<=1.05 and .3<e2<=1.05 and .4<f1<=1.05 and .4<f2<=1.05 and abs(t1)<15 and abs(t2)<15): return 1e6
            return sum(fit(wl(B,loss(v,ds[:k_],16)),n=n_,it=8)[2])+(t1/8)**2+(t2/8)**2
        for x0 in st[:2]:
            r=minimize(f,x0,method='Nelder-Mead',options=dict(maxfev=130,initial_simplex=np.r_[[x0],[x0+np.eye(9)[j]*z for j,z in enumerate((-.08,.2,-.06,-.06,-.06,-.06,.05,2.,2.))]])); best=min(best,(r.fun,r.x),key=lambda q:q[0])
            if time.time()-t0>TL*.6: break
        while time.time()-t0<TL:
            x0=best[1]; r=minimize(f,x0,method='Nelder-Mead',options=dict(maxfev=130,initial_simplex=np.r_[[x0],[x0+np.eye(9)[j]*z for j,z in enumerate((-.06,.15,-.05,-.05,-.05,-.05,.03,1.5,1.5))]])); d=best[0]-r.fun; best=min(best,(r.fun,r.x),key=lambda q:q[0])
            if d<.5: break
        p=best[1]; l=loss(p,ds,36); c=fit(wl(B,l[:k_])); print(f'          WITH losses, {nm}: {s(c[2])} | k {p[0]:.2f} g {p[1]:.2f} side {np.degrees(p[6])%360:.0f} deg'+(f' | ZTF edge-on season foretold {held(c[0],c[4],l[3][ed])}' if k_==3 else ''),'%.0f s'%(time.time()-t0),flush=True); pickle.dump((p,c[0],c[2],c[3]),open(f'eq_{n}_{m}_{k_}.pkl','wb'))
run(int(sys.argv[1]),int(sys.argv[2]),sys.argv[3],float(sys.argv[4]))
