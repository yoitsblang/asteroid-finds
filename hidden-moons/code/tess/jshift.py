import sys; a=sys.argv; from kepl import *
from scipy.optimize import minimize
n=2786; A0=np.array([610.547,616.863,629.511])+2459000; B0=np.array([614.976,621.312,627.63])+2459000; o=orbit(n); o['sc']=1.; S=vec(n,'500@10',2459605,2459645); E=vec(n,'500@-95',2459605,2459645); T=np.ptp(o['t'])
def fit(A,B,kind,a,b):
    def pen(p,full=False):
        if model(o,p) is None: return 1e6
        c=lnp(o,p,True)[0]; ev,e=times(o,p,S,E); q=0; las=[]
        for L,sd in ((A,a),(B,b)):
            tt=np.array([x[2] for x in ev if x[0]==kind and x[1]==sd]); la=np.array([x[3] for x in ev if x[0]==kind and x[1]==sd])
            if not len(tt): return 1e6
            for u in L: i=abs(tt-u).argmin(); q+=((tt[i]-u)/.04)**2; las.append(la[i])
        q+=max(0,abs(np.mean(las))-6)**2; return (c,q,e,np.mean(las)) if full else c+q
    best=None
    for ang in np.arange(0,2*np.pi,np.pi/3):
        q=np.array([0,np.arctan2(o['pole'][1],o['pole'][0]),o['pole'][2],.35*np.cos(ang),.35*np.sin(ang)]); r=minimize(pen,q,method='Nelder-Mead',options=dict(maxiter=220,initial_simplex=q+np.vstack([np.zeros(5),np.eye(5)*[.3/T*1e4,.1,.03,.15,.15]]),xatol=1e-4,fatol=1e-2))
        if best is None or r.fun<best.fun: best=r
    r=minimize(pen,best.x,method='Nelder-Mead',options=dict(maxiter=700,xatol=1e-5,fatol=1e-3)); return r.fun,pen(r.x,True)
P=6.328
for i,s in enumerate(np.r_[0,np.arange(1,16)/16*P]):
    r=min((fit(A0+s,B0+s,'sight',a,b) for a,b in (('front','behind'),('behind','front'))),key=lambda z:z[0]); print('shift %.2f d: together %.1f, Gaia %.1f times+plane %.1f e %.2f latitude %.0f'%(s,r[0],*r[1]),flush=True)
