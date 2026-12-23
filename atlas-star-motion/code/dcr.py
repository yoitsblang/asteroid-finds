"""Second version of the star-motion test: adds the colour effect of the air (DCR, along the direction to the zenith, proportional to tan z) and lets the freezing date free.
residual_k = -c * motion_k * (t - t0) + d * tan z * (zenith direction)_k + const_k ; RA and Dec fitted together, errors by resampling asteroids"""
import pickle,sys,numpy as np; from pmtest import pm,ang2pix_nest
sys.argv=[sys.argv[0]]+sys.argv[1:]; import obs
S=pickle.load(open('stations2.pkl','rb')); rng=np.random.default_rng(0); CO=obs.CO
def zen(st,t,ra,de):
    lon,rc,rs=CO[st][:3]; lat=np.arctan2(rs,rc); T=(t-2451545.0-69.2/86400); gm=np.radians((280.46061837+360.98564736629*T)%360); H=gm+np.radians(lon)-np.radians(ra); d=np.radians(de); sz=np.sin(lat)*np.sin(d)+np.cos(lat)*np.cos(d)*np.cos(H); z=np.arccos(np.clip(sz,-1,1))
    e=-np.cos(lat)*np.sin(H); n=np.sin(lat)*np.cos(d)-np.cos(lat)*np.sin(d)*np.cos(H); s=np.hypot(e,n)+1e-9; tz=np.minimum(np.tan(z),4); return tz*e/s,tz*n/s,np.degrees(z)
def run(st,y0=2016,y1=2027,verbose=True):
    v=np.array(S[st]); y=2000+(v[:,1]-2451545)/365.25; g=(y>=y0)&(y<y1); v,y=v[g],y[g]
    if len(v)<200: return
    m=pm[ang2pix_nest(16,v[:,6],v[:,7])]; ze,zn,z=zen(st,v[:,1],v[:,6],v[:,7]); key=np.unique(v[:,0]*1e5+np.floor(v[:,1]),return_inverse=True)[1]; n=key.max()+1; cnt=np.bincount(key,minlength=n); av=lambda a:np.bincount(key,a,n)/cnt; E=[]
    for c in (0,1): e=v[:,2+c]; q=np.median(e); h=np.percentile(abs(e-q),68)*3.5; E.append(av(np.clip(e,q-h,q+h)))
    T=av(y)-2020; P=[av(m[:,0]),av(m[:,1])]; Z=[av(ze),av(zn)]; ast=av(v[:,0]).astype(int); u,ai=np.unique(ast,return_inverse=True); O=np.ones(n); N=np.zeros(n); W=[1/np.percentile(abs(e-np.median(e)),68) for e in E]
    X=np.r_[np.c_[-P[0]*T,-P[0],Z[0],O,N]*W[0],np.c_[-P[1]*T,-P[1],Z[1],N,O]*W[1]]; Y=np.r_[E[0]*W[0],E[1]*W[1]]; A2=np.r_[ai,ai]
    def fit(w): A=X*w[:,None]; return np.linalg.solve(A.T@X,A.T@Y)
    q=fit(np.ones(2*n)); b=np.array([fit(np.bincount(rng.integers(0,len(u),len(u)),minlength=len(u))[A2].astype(float)) for _ in range(150)]); ep=2020-b[:,1]/b[:,0]; s=b.std(0)
    print('%s %d-%d nights %5d | slope %.2f +- %.2f, date %.1f +- %.1f | air %+.0f +- %.0f mas per tan z | constant RA %+.0f +- %.0f Dec %+.0f +- %.0f | median zenith angle %.0f'%(st,y0,y1-1,n,q[0],s[0],2020-q[1]/q[0],np.percentile(abs(ep-np.median(ep)),68),q[2],s[2],q[3],s[3],q[4],s[4],np.median(z)),flush=True)
if __name__=='__main__':
    for st in ('T05','T08','M22','W68','R17','F51','F52','G96','I41','703','V00','D29','X05'): run(st)
    for st in ('F51','F52'): run(st,2016,2023); run(st,2023,2027)
