import io,contextlib,os
with contextlib.redirect_stdout(io.StringIO()): from pole import *
import numba as nb
nt=np.array([float(R[p[0]][11]) for p in P]); ca=np.array([float(R[p[0]][6] or np.nan) for p in P]); tx=np.array([S0[p[0]][6] or '?' for p in P]); m=D*h; ph=np.array([p[5] for p in P])
A=np.array([p[7][0,0]-p[7][0,1]**2/p[7][1,1] for p in P])*m*m; Y=np.array([p[8][0]-p[7][0,1]/p[7][1,1]*p[8][1] for p in P])*m; E=1/(1+.14**2*A*.7); A,Y=A*E,Y*E
@nb.njit(cache=True,fastmath=True,parallel=False)
def tilt(ax,al,ob,naz,nrot,mm):
    g=np.pi*(1+5**.5); o=0.; ar=0.
    for i in range(naz):
        f=2*np.pi*(i+.5)/naz; p=np.array([np.sin(ob)*np.cos(f),np.cos(ob),np.sin(ob)*np.sin(f)]); w=np.array([p[1],-p[0],0.]) if abs(p[2])>.9 else np.array([-p[1]*0+p[2]*0+0.,-p[2],p[1]]); u=np.cross(p,w); u/=np.sqrt((u**2).sum()); v=np.cross(p,u)
        for k in range(nrot):
            t=2*np.pi*(k+.37*i)/nrot; c,s=np.cos(t),np.sin(t); F=X=Q=0.
            for j in range(mm):
                z=1-(2*j+1)/mm; r=np.sqrt(1-z*z); a0=r*np.cos(g*(j+.5)); a1=r*np.sin(g*(j+.5)); n0=a0/ax[0]; n1=a1/ax[1]; n2=z/ax[2]
                nx=n0*(c*u[0]+s*v[0])+n1*(-s*u[0]+c*v[0])+n2*p[0]; nz=n0*(c*u[2]+s*v[2])+n1*(-s*u[2]+c*v[2])+n2*p[2]
                if nz<=0: continue
                Q+=nz; m0=nx*np.sin(al)+nz*np.cos(al)
                if m0<=0: continue
                I=m0/(m0+nz)*nz; X+=I*(a0*ax[0]*(c*u[0]+s*v[0])+a1*ax[1]*(-s*u[0]+c*v[0])+z*ax[2]*p[0]); F+=I
            o+=X/F; ar+=Q*4*np.pi/mm*ax[0]*ax[1]*ax[2]
    N=naz*nrot; return o/N/np.sqrt(ar/N/np.pi)
BA=np.array([.3,.4,.5,.6,.7,.8,.9,1.]); CB=np.array([.3,.4,.5,.6,.7,.8,.9,1.,1.1]); OB=np.radians(np.arange(0,91,15))
if not os.path.exists('tilt.npy'):
    s=tilt(np.ones(3),np.radians(18),0.,16,6,8000); T=np.array([[[tilt(np.array([1,b,b*c]),np.radians(18),o,24,12,2500)/s for o in OB] for c in CB] for b in BA]); np.save('tilt.npy',T)
T=np.load('tilt.npy'); from scipy.interpolate import RegularGridInterpolator as RG; I=RG((BA,CB,OB),T,bounds_error=False,fill_value=None)
cg=np.linspace(.35,1.1,76); TT=np.array([I(np.c_[np.clip(ba,.3,1),np.full(len(ba),c),np.radians(ob)]) for c in cg])   # [c, asteroid]
def fit(i):
    a=(TT[:,i]**2@A[i]); y=(TT[:,i]@Y[i]); k=y/a; g=y*k; j=g.argmax(); return cg[j],k[j],g[j]
rng=np.random.default_rng(6)
def rep(nme,w):
    i=np.nonzero(w&np.isfinite(ob))[0]
    if len(i)<60: print('  %-26s only %d'%(nme,len(i))); return
    c,k,g=fit(i); B=np.array([fit(rng.choice(i,len(i)))[:2] for _ in range(200)]); print('  %-26s c/b %.2f +- %.2f   k %.3f +- %.3f   DR4 median c/b %.2f   (%d)'%(nme,c,B[:,0].std(),k,B[:,1].std(),np.nanmedian(ca[i]/ba[i]),len(i)),flush=True)
if __name__=='__main__':
    print('model at b/a .7: c/b, tilt 0/45/90:',[(c,[round(float(I((.7,c,np.radians(o)))),3) for o in (0,45,90)]) for c in (.5,.7,.9)])
    al1=al>0; rep('all',al1); rep('table albedo over .045',al>.045); [rep('points %d-%d'%(x,y),(nt>=x)&(nt<y)) for x,y in ((0,40),(40,55),(55,400))]
    W=al>.045
    for x,y in ((0,5),(5,7),(7,10),(10,15),(15,30),(30,100),(100,5000)): rep('period %d-%d h'%(x,y),W&(per>=x)&(per<y))
    for x,y in ((12,16),(16,22),(22,35),(35,60),(60,160)): rep('D %d-%d km'%(x,y),W&(D>=x)&(D<y))
    for t in (('C','Ch','B','Cb','Cg','Cgh'),('S',),('P','D'),('X','M','E')): rep('type '+'/'.join(t),W&np.isin(tx,t))
    for x,y in ((0,.6),(.6,.75),(.75,.85),(.85,1.1)): rep('b/a %.2f-%.2f'%(x,y),W&(ba>=x)&(ba<y))
