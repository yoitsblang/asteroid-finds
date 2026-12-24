"""two ellipsoids (own axes each), covers and shadows, fitted to edge-on TESS + oblique TESS + Gaia magnitudes, for a set ratio g = distance / sum of the facing half lengths (g<1 one waisted body, 1 touching, >1 apart)"""
import sys,time,pickle; from joint import *; from shapev import lcv; from shape3 import pair; from scipy.optimize import minimize
def light(p,D,N=22,g=None):
    k,g_,e1,f1,e2,f2,sh,t1,t2=p; g=g_ if g is None else g; Ce,A,B,C=pair(k,1.,e1,e2,f1,f2); a=g*(A[0]+A[1]); m1=1/(1+k**3); Ce=np.array([-a*(1-m1),a*m1]); out=[]
    c,s=np.cos(sh),np.sin(sh); T=np.array([[c,s,0],[-s,c,0],[0,0,1.]]); x,y=np.radians(t1),np.radians(t2); K=np.array([[1,0,y],[0,1,-x],[-y,x,1.]]); K,_=np.linalg.qr(K); K*=np.sign(np.diag(K))
    for d in D: O=rot(d['O']@K,d['ph'])@T.T; S=rot(d['S']@K,d['ph'])@T.T; out.append(lcv(O,S,Ce,A,B,C,N,.1)[0])
    return out,(a,Ce,A,B,C)
def chi(p,D,N=22,g=None,full=False):
    k,g_,e1,f1,e2,f2,sh,t1,t2=p
    if not(.15<k<=1.0 and .3<e1<=1.05 and .3<e2<=1.05 and .4<f1<=1.05 and .4<f2<=1.05 and abs(t1)<25 and abs(t2)<25 and (g is not None or .5<g_<5)): return 1e7
    M,_=light(p,D,N,g); ch=[]; pr=[]
    for d,m in zip(D,M):
        w=1/d['e']; X=m[:,None] if d['al'] is None else np.c_[m,m*(d['al']-.3)]; q=np.linalg.lstsq(X*w[:,None],d['y']*w,rcond=None)[0]; r=X@q; pr.append(r); ch.append((((d['y']-r)*w)**2).sum())
    return (ch,pr) if full else sum(ch)+(t1/8)**2+(t2/8)**2
if __name__=='__main__':
    n,m=int(sys.argv[1]),int(sys.argv[2]); gs=[float(z) for z in sys.argv[3].split(',')]; TL=float(sys.argv[4]); _,edge,obl=CASES[n]; sp,h,D=sets(n,m,edge,obl); la=np.radians(longaxis(inertia(*shape(h))[2])[0]); print(n,'pole %.0f %.0f'%(sp.lam,sp.bet),flush=True); R=[]
    for g in gs:
        t0=time.time(); best=(1e9,None); G=None if g<0 else g
        for k,e in ((.75,.7),(.55,.8),(.9,.55)):
            for s0 in (la,la+np.pi):
                x0=np.array([k,1.8 if g<0 else g,e,.95,e,.95,s0,0.,0.]); r=minimize(chi,x0,args=(D,14,G),method='Nelder-Mead',options=dict(maxfev=260,initial_simplex=np.r_[[x0],[x0+np.eye(9)[j]*z for j,z in enumerate((.1,.3,-.12,-.1,-.12,-.1,.12,3.,3.))]])); 
                if r.fun<best[0]: best=(r.fun,r.x)
                if time.time()-t0>TL*.6: break
        while time.time()-t0<TL:
            x0=best[1]; r=minimize(chi,x0,args=(D,20,G),method='Nelder-Mead',options=dict(maxfev=400,initial_simplex=np.r_[[x0],[x0+np.eye(9)[j]*z for j,z in enumerate((.06,.15,-.06,-.06,-.06,-.06,.05,1.5,1.5))]])); 
            if r.fun>best[0]-.5 : best=min(best,(r.fun,r.x),key=lambda z:z[0]); break
            best=(r.fun,r.x)
        p=best[1]; ch,pr=chi(p,D,30,G,True); _,(a,Ce,A,B,C)=light(p,D,6,G); rho=3*np.pi*a**3/(6.674e-11*(sp.P*3600)**2)/1000; R.append((g,p,ch,a,pr)); print('g %.2f chi2 edge/oblique/Gaia %s total %.0f | k %.2f a %.2f R, gap %.2f R, body1 b/a %.2f c/b %.2f body2 %.2f %.2f tilt %.0f %.0f density %.2f'%(a/(A[0]+A[1]),' '.join('%.0f'%c for c in ch),sum(ch),p[0],a,a-A[0]-A[1],*p[2:6],p[7],p[8],rho),flush=True)
    pickle.dump(R,open(f'F:/Lopside/referee/tess/pf_{n}_{m}_{sys.argv[5]}.pkl','wb'))
