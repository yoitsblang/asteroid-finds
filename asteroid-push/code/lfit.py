"""One small asteroid: orbit from Gaia DR4 (and Rubin), partials for the masses of the big ones that passed it."""
from lobs import *
OFF=np.load('F:/Masses/gaia_off.npy')/AU; HE=np.asarray(np.load('F:/Yark/pert_long.npy',mmap_mode='r')); LX=5000
@nb.njit(cache=True)
def dense(ts,TS,XS,VS,AS,IS,IV,n,X,PA,V):
    """position (quintic), velocity and partials (cubic) at times ts from the kept steps (TS monotone in either direction)"""
    up=TS[n-1]>TS[0]
    for q in range(len(ts)):
        t=ts[q]; lo=0; hi=n-1
        while hi-lo>1:
            m=(lo+hi)//2
            if (TS[m]<=t)==up: lo=m
            else: hi=m
        h=TS[lo+1]-TS[lo]; s=(t-TS[lo])/h; s2=s*s; s3=s2*s; s4=s3*s; s5=s4*s; a=1-10*s3+15*s4-6*s5; b=(s-6*s3+8*s4-3*s5)*h; c=(.5*s2-1.5*s3+1.5*s4-.5*s5)*h*h; d=10*s3-15*s4+6*s5; e=(-4*s3+7*s4-3*s5)*h; f=(.5*s3-s4+.5*s5)*h*h; X[q]=a*XS[lo]+b*VS[lo]+c*AS[lo]+d*XS[lo+1]+e*VS[lo+1]+f*AS[lo+1]; V[q]=VS[lo]+(VS[lo+1]-VS[lo])*s
        a=2*s3-3*s2+1; b=(s3-2*s2+s)*h; d=3*s2-2*s3; e=(s3-s2)*h; PA[q]=a*IS[lo]+b*IV[lo]+d*IS[lo+1]+e*IV[lo+1]
SV={}
def start(n):
    if not SV:
        import csv as cs
        for r in cs.DictReader(open('F:/GaiaDR4/data/sso/sso_source.csv',encoding='utf8')):
            try: SV[int(r['number_mp'])]=(float(r['epoch_state_vector']),[float(x) for x in r['h_state_vector'].strip('()').split(',')])
            except ValueError: pass
    e,s=SV[n]; t=tcb2tdb(2455197.5+e); P,V=pl(t); s=np.array(s); return t,s[:3]+P[0],s[3:]+V[0]
class Test:
    def __init__(z,n,Hmag=None,gaiarows=None,rub=None,stn=('X05',)):
        z.n=n; r,tid=gaiarows; g=gaia(r,tid); z.blocks=[]; T=[];O=[];U=[];A=[];VR=[];VS=[];B=[]
        for k,(q,vr,vs) in enumerate(g):
            t=tcb2tdb(2455197.5+q[:,1]); u,ea,ed=unit(q[:,2],q[:,3]); pa=np.radians(q[:,10])[:,None]; T.append(t); O.append(q[:,11:14]*(1-LB)-np.vander((t-2457800)/1000,4)@OFF); U.append(u); A.append(np.sin(pa)*ea+np.cos(pa)*ed); VR.append(vr); VS.append(vs); B.append(np.full(len(q),k))
        z.T,z.O,z.U,z.A,z.VR,z.VS,z.B=[np.concatenate(x) for x in (T,O,U,A,VR,VS,B)]; z.ph=np.concatenate([q[:,18] for q,_,_ in g]); z.gm=np.nanmedian(np.concatenate([q[:,17] for q,_,_ in g])); z.gres=np.concatenate([q[:,19] for q,_,_ in g]); z.ng=len(g)
        R=ground(rub or [],stn); z.R=R
        if R: a=np.array([x[:8] for x in R]); z.rT=a[:,0]; z.rO=a[:,3:6]; z.rU,z.rE,z.rN=unit(a[:,1],a[:,2]); z.rs=a[:,6:8]; z.rb=[x[8] for x in R]; z.rst=[x[9] for x in R]
        else: z.rT=np.zeros(0)
        z.H=Hmag; z.D=1329/np.sqrt(.15)*10**(-Hmag/5) if Hmag else 5.; z.t0,z.x,z.v=start(n); z.A2=0.
    def integrate(z,GM,jm,tol=1e-12,hmax=8.):
        gm=GM*KM
        if z.n in PIX: gm=gm.copy(); gm[PIX[z.n]]=0
        nv=7+len(jm); jm=np.array(jm,np.int64); lo=min(z.T.min(),z.rT.min() if len(z.rT) else 9e9)-.05; hi=max(z.T.max(),z.rT.max() if len(z.rT) else 0)+.05; z.seg=[]
        for te in (lo,hi):
            if (te-z.t0)*(1 if te==hi else -1)<=0: z.seg.append(None); continue
            TS=np.zeros(LX);XS,VS_,AS=[np.zeros((LX,3)) for _ in range(3)]; IS,IV=[np.zeros((LX,nv,3)) for _ in range(2)]; m=integ(z.t0,z.x,z.v,z.A2,te,gm,jm,HE,GMP,CC,INIT,LEN,DEG,RA,RB,RC,E3,E5,tol,hmax,TS,XS,VS_,AS,IS,IV); 
            if m>=LX: raise RuntimeError('too many steps')
            z.seg.append((TS,XS,VS_,AS,IS,IV,m))
        z.nv=nv
    def at(z,t):
        X=np.zeros((len(t),3)); V=X.copy(); P=np.zeros((len(t),z.nv,3))
        for k,s in enumerate(z.seg):
            w=(t<z.t0) if k==0 else (t>=z.t0)
            if w.any() and s: a,b,c=np.zeros((w.sum(),3)),np.zeros((w.sum(),z.nv,3)),np.zeros((w.sum(),3)); dense(t[w],*s,a,b,c); X[w],P[w],V[w]=a,b,c
        return X,V,P
    def look(z,t,O,kd=(1.,0.)):
        """direction seen from O at time t: light time, bending by the Sun (kd: share of finite-distance and star bending; Gaia 1,0; ground 1,-1), distance, partials"""
        tau=np.full(len(t),.01)
        for _ in range(3): X,V,P=z.at(t-tau); d=X-O; D=np.linalg.norm(d,axis=1); tau=D/173.1446326846693
        u=d/D[:,None]; S=np.array([pl(x)[0][0] for x in t]); E=O-S; b=np.array([np.dot(kd,deflect(a,e,q)) for a,e,q in zip(u,E,D)]); z._s=S
        hs=X-S; r=np.linalg.norm(hs,axis=1); ca=((hs*d).sum(1)/r/D).clip(-1,1); al=np.arccos(ca); f=lambert(al); p=S-X; p-=(p*u).sum(1)[:,None]*u; pn=np.linalg.norm(p,axis=1)[:,None]+1e-30
        return u+b,D,P,(p/pn)*(f*z.D/2/AU/D)[:,None],al
    def residuals(z,kp=.5):
        """Gaia along-scan residuals per CCD and per transit, Rubin residuals (mas), with design matrices"""
        u,D,P,ph,al=z.look(z.T,z.O); z.r1=((z.U-u-kp*ph)*z.A).sum(1)/MAS; H1=np.einsum('nvk,nk->nv',P,z.A)/D[:,None]/MAS; o=[];h=[];s=[];z.keep=np.ones(len(z.T),bool); z.tt=[]
        for k in range(z.ng):
            w=np.nonzero(z.B==k)[0]; m=np.median(z.r1[w]); w2=w[abs(z.r1[w]-m)<5*np.sqrt(z.VR[w])+.3]; z.keep[np.setdiff1d(w,w2)]=False
            if len(w2)==0: w2=w
            W=1/z.VR[w2]; o.append((W*z.r1[w2]).sum()/W.sum()); h.append((W[:,None]*H1[w2]).sum(0)/W.sum()); s.append(np.sqrt(1/W.sum()+np.median(z.VS[w2])+(.015*z.D/AU/D[w2].mean()/MAS)**2)); z.tt.append(z.T[w2].mean())
        z.o,z.h,z.s=np.array(o),np.array(h),np.array(s); z.tt=np.array(z.tt)
        if len(z.rT):
            u,D,P,ph,al=z.look(z.rT,z.rO,(1.,-1.)); d=(z.rU-u-kp*ph)/MAS; z.ro=np.c_[(d*z.rE).sum(1),(d*z.rN).sum(1)]; z.rh=np.stack([np.einsum('nvk,nk->nv',P,z.rE),np.einsum('nvk,nk->nv',P,z.rN)],1)/D[:,None,None]/MAS
def lambert(a):
    """offset of the light centre of a Lambert sphere towards the Sun, in radii"""
    return 3*np.pi/16*np.sin(a)*(1+np.cos(a))/(np.sin(a)+(np.pi-a)*np.cos(a))
