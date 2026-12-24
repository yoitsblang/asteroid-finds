"""Gaia + the measured dip times: how much worse does Gaia get if the orbit must give the dips? joint.py n j0 j1  A:t,t,t B:t,t"""
from kepl import *
from scipy.optimize import minimize
n,j0,j1=int(sys.argv[1]),float(sys.argv[2]),float(sys.argv[3]); A=[2459000+float(x) for x in sys.argv[4].split(',')]; B=[2459000+float(x) for x in sys.argv[5].split(',')]; o=orbit(n); o['sc']=1.; S=vec(n,'500@10',j0,j1); E=vec(n,'500@-95',j0,j1); c0=lnp(o,np.array([0,np.arctan2(o['pole'][1],o['pole'][0]),o['pole'][2],1e-6,0]),True)[0]; T=np.ptp(o['t']); print('circle, Gaia alone: %.1f'%c0,'N',len(o['base'][1]))
for kind in ('sight','shadow'):
    for a,b in (('front','behind'),('behind','front')):
        def pen(p,full=False):
            m=lnp(o,p,True) if model(o,p) is not None else None
            if m is None or m is -np.inf: return 1e6
            ev,e=times(o,p,S,E); q=0; dt=[]
            for L,sd in ((A,a),(B,b)):
                tt=np.array([x[2] for x in ev if x[0]==kind and x[1]==sd]); la=[x[3] for x in ev if x[0]==kind and x[1]==sd]
                if not len(tt): return 1e6
                for u in L: i=abs(tt-u).argmin(); q+=((tt[i]-u)/.04)**2; dt.append((tt[i]-u,la[i]))
            return (m[0],q,dt,e,m[1]) if full else m[0]+q
        best=None
        for ang in np.arange(0,2*np.pi,np.pi/4):
            for ee in (.2,.45):
                q=np.array([0,np.arctan2(o['pole'][1],o['pole'][0]),o['pole'][2],ee*np.cos(ang),ee*np.sin(ang)]); r=minimize(pen,q,method='Nelder-Mead',options=dict(maxiter=260,initial_simplex=q+np.vstack([np.zeros(5),np.eye(5)*[.3/T*1e4,.1,.03,.15,.15]]),xatol=1e-4,fatol=1e-2))
                if best is None or r.fun<best.fun: best=r
        r=minimize(pen,best.x,method='Nelder-Mead',options=dict(maxiter=1500,xatol=1e-5,fatol=1e-3)); g,q,dt,e,z=pen(r.x,True); f=o['f']+r.x[0]*1e-4; print('%-6s A moon %-6s B moon %-6s: Gaia %.1f, times %.1f, e %.3f, P %.5f, R %.2f km'%(kind,a,b,g,q,e,1/f,np.hypot(*z)),'pole lon %.0f lat %.0f (equator)'%(np.degrees(r.x[1])%360,np.degrees(np.arcsin(r.x[2]))),' '.join('%+.3f(%.0f)'%x for x in dt),flush=True)
