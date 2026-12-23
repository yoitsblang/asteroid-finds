"""Force model and integrator: Sun, planets, Moon, Pluto (DE440), relativity of the Sun, 1,005 asteroids. DOP853 with step control, orbit partials, mass partials, a small along-track drift (A2)."""
import numpy as np,numba as nb,json,os,time
from lspk import *; from scipy.integrate._ivp import dop853_coefficients as dc
RA=dc.A[:12,:12].copy(); RB=dc.B.copy(); RC=dc.C[:12].copy(); E3=dc.E3[:12].copy(); E5=dc.E5[:12].copy(); C2=(299792.458*86400/AU)**2; TR=2458000.5; HS=2.0
PT=json.load(open('F:/Masses/pert.json')); PNUM=np.array([int(p) for p in PT]); PGM0=np.array([PT[str(p)]['fin'] or PT[str(p)]['gm'] for p in PNUM]); PIX={int(p):k for k,p in enumerate(PNUM)}
@nb.njit(cache=True,fastmath=True)
def grav(X,V,t,gm,Pp,Pv,gp,out):
    """accelerations of the big asteroids: Sun and planets, each other, relativity"""
    n=len(X)
    for i in range(n):
        a0=a1=a2=0.; x0,x1,x2=X[i]
        for j in range(11): d0=Pp[j,0]-x0; d1=Pp[j,1]-x1; d2=Pp[j,2]-x2; r=d0*d0+d1*d1+d2*d2; q=gp[j]/(r*np.sqrt(r)); a0+=q*d0; a1+=q*d1; a2+=q*d2
        for j in range(n): d0=X[j,0]-x0; d1=X[j,1]-x1; d2=X[j,2]-x2; r=d0*d0+d1*d1+d2*d2+1e-30; q=gm[j]/(r*np.sqrt(r)); a0+=q*d0; a1+=q*d1; a2+=q*d2
        s0=x0-Pp[0,0]; s1=x1-Pp[0,1]; s2=x2-Pp[0,2]; w0=V[i,0]-Pv[0,0]; w1=V[i,1]-Pv[0,1]; w2=V[i,2]-Pv[0,2]; r=np.sqrt(s0*s0+s1*s1+s2*s2); vv=w0*w0+w1*w1+w2*w2; rv=s0*w0+s1*w1+s2*w2; g=gp[0]; k=g/(C2*r**3); b=4*g/r-vv; a0+=k*(b*s0+4*rv*w0); a1+=k*(b*s1+4*rv*w1); a2+=k*(b*s2+4*rv*w2); out[i,0]=a0; out[i,1]=a1; out[i,2]=a2
def ephem():
    """positions of the big asteroids every 2 days, 2014.3 to 2026.1: fixed DOP853 steps"""
    f='F:/Masses/pert_eph.npy'
    if os.path.exists(f): return np.load(f,mmap_mode=None)
    S=json.load(open('F:/Masses/pert_state.json')); Y=np.array([S[str(p)] for p in PNUM]); gm=PGM0*KM; k0=-590; k1=1560; n=len(Y); H=np.zeros((k1-k0+1,9,n)); P=np.zeros((11,3)); W=np.zeros((11,3)); t0=time.time()
    for sg in (1,-1):
        X,V=Y[:,:3].copy(),Y[:,3:].copy(); h=sg*HS
        for k in range(0,(k1 if sg>0 else -k0)+1):
            t=TR+k*h; KX=np.zeros((12,n,3)); KV=np.zeros((12,n,3))
            for s in range(12):
                x=X+h*np.tensordot(RA[s,:s],KX[:s],1) if s else X.copy(); v=V+h*np.tensordot(RA[s,:s],KV[:s],1) if s else V.copy(); planets(t+RC[s]*h,CC,INIT,LEN,DEG,P,W); grav(x,v,t,gm,P,W,GMP,KV[s]); KX[s]=v
            H[sg*k-k0,:3]=X.T; H[sg*k-k0,3:6]=V.T; H[sg*k-k0,6:]=KV[0].T; X=X+h*np.tensordot(RB,KX,1); V=V+h*np.tensordot(RB,KV,1)
        print('ephemeris',sg,'%.0f s'%(time.time()-t0),flush=True)
    np.save(f,H); return H
HK0=TR-4500*HS
@nb.njit(cache=True,fastmath=True)
def pertpos(t,H,PX):
    s=(t-HK0)/HS; k=int(s); s-=k; h=HS; s2=s*s; s3=s2*s; s4=s3*s; s5=s4*s; a=1-10*s3+15*s4-6*s5; b=(s-6*s3+8*s4-3*s5)*h; c=(.5*s2-1.5*s3+1.5*s4-.5*s5)*h*h; d=10*s3-15*s4+6*s5; e=(-4*s3+7*s4-3*s5)*h; f=(.5*s3-s4+.5*s5)*h*h
    for q in range(3):
        for i in range(H.shape[2]): PX[q,i]=a*H[k,q,i]+b*H[k,q+3,i]+c*H[k,q+6,i]+d*H[k+1,q,i]+e*H[k+1,q+3,i]+f*H[k+1,q+6,i]
@nb.njit(cache=True,fastmath=True)
def force(t,x,v,xi,dv,A2,gm,jm,H,PX,Pp,Pv,gp,CC,INIT,LEN,DEG,a,da):
    """x,v one body; xi[nv,3] partials: 0-5 state, 6 A2, then masses jm (per km3/s2)"""
    planets(t,CC,INIT,LEN,DEG,Pp,Pv); pertpos(t,H,PX); J=np.zeros((3,3)); a[:]=0; d=np.zeros(3)
    for j in range(11):
        r2=0.
        for q in range(3): d[q]=Pp[j,q]-x[q]; r2+=d[q]*d[q]
        r=np.sqrt(r2); g=gp[j]/(r2*r)
        for q in range(3):
            a[q]+=g*d[q]
            for w in range(3): J[q,w]+=3*g*d[q]*d[w]/r2
            J[q,q]-=g
    a0=a1=a2=0.; x0,x1,x2=x
    for i in range(PX.shape[1]): d0=PX[0,i]-x0; d1=PX[1,i]-x1; d2=PX[2,i]-x2; r2=d0*d0+d1*d1+d2*d2+1e-30; g=gm[i]/(r2*np.sqrt(r2)); a0+=g*d0; a1+=g*d1; a2+=g*d2
    a[0]+=a0; a[1]+=a1; a[2]+=a2
    s=x-Pp[0]; w=v-Pv[0]; r=np.sqrt((s*s).sum()); vv=(w*w).sum(); rv=(s*w).sum(); k=gp[0]/(C2*r**3); b=4*gp[0]/r-vv; vn=np.sqrt(vv)
    for q in range(3): a[q]+=k*(b*s[q]+4*rv*w[q])+A2*w[q]/vn/(r*r)
    for i in range(len(xi)):
        for q in range(3): da[i,q]=J[q,0]*xi[i,0]+J[q,1]*xi[i,1]+J[q,2]*xi[i,2]
    if len(xi)>6:
        for q in range(3): da[6,q]+=w[q]/vn/(r*r)
        for i in range(len(jm)):
            m=jm[i]
            if m==-1:
                for q in range(3): da[7+i,q]+=s[q]/r**3
                continue
            if m==-2:
                hx=s[1]*w[2]-s[2]*w[1]; hy=s[2]*w[0]-s[0]*w[2]; hz=s[0]*w[1]-s[1]*w[0]; hh=np.sqrt(hx*hx+hy*hy+hz*hz); da[7+i,0]+=hx/hh/(r*r); da[7+i,1]+=hy/hh/(r*r); da[7+i,2]+=hz/hh/(r*r)
                continue
            d0=PX[0,m]-x0; d1=PX[1,m]-x1; d2=PX[2,m]-x2; r2=d0*d0+d1*d1+d2*d2; g=KM/(r2*np.sqrt(r2)); da[7+i,0]+=g*d0; da[7+i,1]+=g*d1; da[7+i,2]+=g*d2
@nb.njit(cache=True)
def integ(t0,x,v,A2,tend,gm,jm,H,gp,CC,INIT,LEN,DEG,RA,RB,RC,E3,E5,tol,hmax,TS,XS,VS,AS,IS,IV):
    """from t0 to tend; every step kept: time, position, velocity, acceleration, partials"""
    nv=7+len(jm); sg=1. if tend>t0 else -1.; h=sg*2.; t=t0; x=x.copy(); v=v.copy(); xi=np.zeros((nv,3)); et=np.zeros((nv,3))
    for q in range(3): xi[q,q]=1.; et[3+q,q]=1.
    PX=np.zeros((3,H.shape[2])); Pp=np.zeros((11,3)); Pv=np.zeros((11,3)); KX=np.zeros((13,3)); KV=np.zeros((13,3)); LX=np.zeros((13,nv,3)); LV=np.zeros((13,nv,3)); force(t,x,v,xi,et,A2,gm,jm,H,PX,Pp,Pv,gp,CC,INIT,LEN,DEG,KV[0],LV[0]); n=0
    while True:
        TS[n]=t; XS[n]=x; VS[n]=v; AS[n]=KV[0]; IS[n]=xi; IV[n]=et; n+=1
        if abs(tend-t)<1e-9 or n>=len(TS): break
        while True:
            if abs(h)>abs(tend-t): h=tend-t
            KX[0]=v; LX[0]=et
            for s in range(1,12):
                y=x.copy(); u=v.copy(); a=xi.copy(); b=et.copy()
                for m in range(s):
                    c=RA[s,m]*h
                    if c!=0: y+=c*KX[m]; u+=c*KV[m]; a+=c*LX[m]; b+=c*LV[m]
                KX[s]=u; LX[s]=b; force(t+RC[s]*h,y,u,a,b,A2,gm,jm,H,PX,Pp,Pv,gp,CC,INIT,LEN,DEG,KV[s],LV[s])
            e5=0.; e3=0.
            for q in range(3):
                p5=p3=w5=w3=0.
                for s in range(12): p5+=E5[s]*KX[s,q]; p3+=E3[s]*KX[s,q]; w5+=E5[s]*KV[s,q]; w3+=E3[s]*KV[s,q]
                e5+=(p5/tol)**2+(w5/tol*50)**2; e3+=(p3/tol)**2+(w3/tol*50)**2
            er=abs(h)*e5/np.sqrt((e5+.01*e3)*6+1e-300)
            if er<1: break
            h*=max(.2,.9*er**-.125)
        for s in range(12): c=RB[s]*h; x+=c*KX[s]; v+=c*KV[s]; xi+=c*LX[s]; et+=c*LV[s]
        t+=h; force(t,x,v,xi,et,A2,gm,jm,H,PX,Pp,Pv,gp,CC,INIT,LEN,DEG,KV[0],LV[0]); h*=min(3.,max(.3,.9*(er+1e-10)**-.125)); h=sg*min(abs(h),hmax)
    return n
if __name__=='__main__':
    H=ephem(); print(H.shape); 
    import urllib.request,urllib.parse
    PX=np.zeros((3,H.shape[2]))
    for n in (1,4,16,87,704):
        q={'format':'text','COMMAND':f"'{n};'",'OBJ_DATA':'NO','MAKE_EPHEM':'YES','EPHEM_TYPE':'VECTORS','CENTER':"'500@0'",'TLIST':"'2456900.5' '2460900.5'",'REF_PLANE':'FRAME','OUT_UNITS':"'AU-D'",'VEC_TABLE':'2','CSV_FORMAT':'YES'}
        x=urllib.request.urlopen('https://ssd.jpl.nasa.gov/api/horizons.api?'+urllib.parse.urlencode(q),timeout=60).read().decode().split('$$SOE')[1].split('$$EOE')[0].strip().split('\n')
        for l in x: c=l.split(','); pertpos(float(c[0]),H,PX); print(n,c[0].strip(),'difference to Horizons, km:',np.round((PX[:,PIX[n]]-np.array([float(z) for z in c[2:5]]))*AU,2))
