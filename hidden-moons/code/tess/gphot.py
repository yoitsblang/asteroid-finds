"""TEST O: does Gaia's own brightness drop when the circle orbit says that the two bodies cover or shade each other?"""
import sys; sys.argv=['x']
from geo import *
from scipy.interpolate import CubicSpline
F={z['number']:z for z in json.load(open('F:/Moons/final.json')) if z['cls']=='A' and z['number'] not in (3626,3930,16941,26382)}; G={}
CF='gphot_raw.npy'
if not os.path.exists(CF):
    out=[]
    for f in sorted(glob.glob('F:/Masses/gaia/*.npy')+glob.glob('F:/Yark/gaia/*.npy')):
        if f.endswith('_t.npy'): continue
        X=np.load(f,mmap_mode='r'); n=np.asarray(X[:,0]).astype(int); i=np.nonzero(np.isin(n,list(F)))[0]
        if len(i): out.append(np.array(X[i]))
    np.save(CF,np.concatenate(out))
A=np.load(CF); print(A.shape,len(set(A[:,0])))
VC='gphot_vec.json'; VV=json.load(open(VC)) if os.path.exists(VC) else {}
def model(n):
    z=F[n]; X=A[A[:,0]==n]; t=X[:,1]+(2455197.5 if X[0,1]<1e5 else 0); u=np.unique(np.round(t,2)); T=np.array([t[abs(t-q)<.02].mean() for q in u]); M=np.array([np.nanmedian(X[abs(t-q)<.02,17]) for q in u]); gp=np.array([X[abs(t-q)<.02][0,11:14] for q in u]); ph=np.array([X[abs(t-q)<.02][0,18] for q in u]); ok=np.isfinite(M); T,M,gp,ph=T[ok],M[ok],gp[ok],ph[ok]
    if str(n) not in VV: VV[str(n)]=vec(n,'500@10',2456850.,2458950.,'8d').tolist(); json.dump(VV,open(VC,'w'))
    v=np.array(VV[str(n)]); S=CubicSpline(v[:,0],v[:,1:])(T); g=gp*(AU if abs(gp).max()<10 else 1); d=S-g; r_=np.linalg.norm(S,axis=1); d_=np.linalg.norm(d,axis=1); m=M-5*np.log10(r_*d_/AU**2); L=np.arctan2(S[:,1],S[:,0]); B=np.c_[np.ones(len(T)),ph-ph.mean(),np.cos(L),np.sin(L),np.cos(2*L),np.sin(2*L)]; return z,T,m,B,S/r_[:,None],d/d_[:,None],d_
def dim(o,z,T,us,ue,d_,turn,ns=41):
    """expected fractional loss of light, blurred over the phase error"""
    k=z['k1'] if z['k1'] and np.isfinite(z['k1']) else .4; R1=z['D']/2/np.sqrt(1+k*k); R2=k*R1; a=z['a']; Q,yy,V,s=o['base']; amp=np.hypot(*o['z']); w=2*np.pi*o['f']; X=np.c_[V@o['a']*np.cos(w*o['t'])+V@o['b']*np.sin(w*o['t']),V@o['b']*np.cos(w*o['t'])-V@o['a']*np.sin(w*o['t'])]; X=X-Q@(Q.T@X); sa=np.sqrt(np.trace(np.linalg.inv(X.T@X))/2)/amp*max(1,z['left'])**.5; out=np.zeros(len(T)); W=0
    for q in np.linspace(-2,2,ns):
        th=phase0(o)+w*(T-d_/CL/86400-o['tm'])+turn+q*sa; p=a*(np.cos(th)[:,None]*o['a']+np.sin(th)[:,None]*o['b']); g=np.exp(-q*q/2); W+=g; loss=np.zeros((2,len(T)))
        for i,u in enumerate((us,ue)):
            al=(p*u).sum(1); sep=np.linalg.norm(p-al[:,None]*u,axis=1); fr=np.clip((R1+R2-sep)/(2*min(R1,R2)),0,1); loss[i]=fr*k*k/(1+k*k)
        out+=g*loss.max(0)
    return out/W,sa
INJ=float(os.environ.get('INJ','0'))
turns=[0]+([2.0] if INJ else [])+[s*np.pi*f for s in (1,) for f in np.linspace(.1,.9,24)]; N=np.zeros((25,)); D2=np.zeros(25); per={}
for n in sorted(F):
    try: z,T,m,B,us,ue,d_=model(n); o=orbit(n)
    except Exception as e: print(n,'ERR',repr(e)[:80]); continue
    if len(T)<25: continue
    if INJ: m=m+1.0857*dim(o0:=orbit(n),z,T,us,ue,d_,2.0)[0]*INJ
    y=m.copy(); w=np.ones(len(y))
    for _ in range(6): x=np.linalg.lstsq(B*w[:,None],y*w,rcond=None)[0]; e=y-B@x; s=1.4826*np.median(abs(e)); w=np.sqrt(1/(1+(e/2.5/s)**2))
    e=-e; s=np.sqrt((w*w*e*e).sum()/(w*w).sum()*len(y)/(len(y)-6)); H=np.linalg.qr(B*w[:,None])[0]; r=[]
    for i,tu in enumerate(turns):
        p,sa=dim(o,z,T,us,ue,d_,tu); p=1.0857*p*w; p=p-H@(H.T@p); yy=(y-B@x)*w; a_=(p*yy).sum()/s**2; b_=(p*p).sum()/s**2; r.append((a_,b_))
    r=np.array(r); per[n]=r; print('%6d %d passages, spread %.3f mag, phase error %.3f of an orbit, strength expected %.2f sigma, b %.2f+-%.2f'%(n,len(T),s,sa/2/np.pi,np.sqrt(r[0,1]),r[0,0]/max(r[0,1],1e-9),1/np.sqrt(max(r[0,1],1e-9))),flush=True)
R=sum(per.values()); b=R[:,0]/R[:,1]; er=1/np.sqrt(R[:,1]); print('ALL: b %.2f+-%.2f; turned: mean %.2f, spread %.2f, highest %.2f; %d of 24 as high'%(b[0],er[0],b[1:].mean(),b[1:].std(),b[1:].max(),(b[1:]>=b[0]).sum())); print(np.round(b[1:],2)); 
if INJ: print('planted b = %.1f at turn 2.0 rad, found %.2f+-%.2f'%(INJ,b[1],er[1]))
else: json.dump({str(k):v.tolist() for k,v in per.items()},open('gphot.json','w'))
def tell(nm,K):
    R=sum(per[k] for k in K if k in per); b=R[:,0]/R[:,1]; e=1/np.sqrt(R[:,1]); print('%-34s b %.2f+-%.2f (%.1f errors); turned mean %.2f spread %.2f highest %.2f lowest %.2f; as high: %d of 24'%(nm,b[0],e[0],b[0]/e[0],b[1:].mean(),b[1:].std(),b[1:].max(),b[1:].min(),(b[1:]>=b[0]).sum()))
kn=[k for k in per if F[k]['known']]; nw=[k for k in per if not F[k]['known']]; tell('all',list(per)); tell('known doubles',kn); tell('not known',nw); tell('without 4350',[k for k in per if k!=4350]); tell('not known, without 6364',[k for k in nw if k!=6364]); tell('6364',[6364]); tell('4350',[4350])
