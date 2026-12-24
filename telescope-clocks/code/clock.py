"""Clock error of every telescope: nightly residuals against drift-free Gaia orbits (night/) on the apparent motion of the asteroid across the sky. Writes clock/rows.npy: key, two-year bin, t, number, count, res RA, res Dec, rate RA, rate Dec (mas, mas per second)."""
import glob,pickle,sys,os,time,numpy as np; sys.path[:0]=['F:/Yark','F:/Masses']; os.chdir('F:/Masses'); from lspk import pl,GMP; os.chdir('F:/Yark'); from grade import key,yr2
GM=GMP[0]; J0=2451545.; g_=np.arange(2449000.5,2461500.5,1.); 
if not os.path.exists('clock/earth.npy'): E=np.array([np.r_[pl(t)[0][3]-pl(t)[0][0],pl(t)[1][3]-pl(t)[1][0]] for t in g_]); np.save('clock/earth.npy',E)
E=np.load('clock/earth.npy')
def earth(t):
    i=((t-g_[0]).astype(int)).clip(0,len(g_)-2); h=(t-g_[i])[:,None]; a,b=E[i],E[i+1]; s=h; return a[:,:3]*(1-3*s*s+2*s**3)+b[:,:3]*(3*s*s-2*s**3)+a[:,3:]*(s-2*s*s+s**3)+b[:,3:]*(s**3-s*s)
def kepler(r0,v0,dt):
    r=np.linalg.norm(r0); a=1/(2/r-v0@v0/GM); n=np.sqrt(GM/a**3); ec=1-r/a; es=(r0@v0)/np.sqrt(GM*a); M=n*dt; x=M.copy()
    for _ in range(12): f=x-ec*np.sin(x)+es*(1-np.cos(x))-M; x-=f/(1-ec*np.cos(x)+es*np.sin(x))
    c,s=np.cos(x),np.sin(x); F=1-a/r*(1-c); G=dt+np.sqrt(a**3/GM)*(s-x); return F[:,None]*r0+G[:,None]*v0
def rates(q,t):
    s=pl(q['t0']); r0=q['x']-s[0][0]; v0=q['v']-s[1][0]; h=.01; P=[]
    for d in (-h,h):
        T=t+J0+d; e=earth(T); u=kepler(r0,v0,T-q['t0'])-e; u=kepler(r0,v0,T-q['t0']-np.linalg.norm(u,axis=1)/173.14463)-e; P.append(u/np.linalg.norm(u,axis=1)[:,None])
    m=(P[0]+P[1])/2; w=(P[1]-P[0])/(2*h*86400)*206264806.2; c=np.hypot(m[:,0],m[:,1]); ea=np.c_[-m[:,1]/c,m[:,0]/c,0*c]; ed=np.c_[-m[:,2]*m[:,0]/c,-m[:,2]*m[:,1]/c,c]; return (w*ea).sum(1),(w*ed).sum(1),np.arctan2(m[:,1],m[:,0]),np.arcsin(m[:,2])
if __name__=='__main__':
    t0=time.time(); L=[]
    for f in sorted(glob.glob('night/[hsyz]*.pkl')):
        P=pickle.load(open('out/'+os.path.basename(f),'rb'))
        for n,o in pickle.load(open(f,'rb')).items():
            if P[n]['sv']>8e-3: continue
            o=o[np.isfinite(o[:,4])]; t=o[:,0].astype(float); 
            if len(o)<3: continue
            a,b,ra,de=rates(P[n],t); L.append(np.c_[key(o)*32+yr2(t),t,np.full(len(o),n),o[:,3],o[:,4],o[:,5],a,b,ra,de,np.full(len(o),P[n]['g']),np.full(len(o),P[n]['a'])])
        if time.time()-t0>float(sys.argv[1]): break
    D=np.concatenate(L); import json
    CO=json.load(open('clock/codes.json')); st=(D[:,0].astype(np.int64)//32)//256; lon=np.full(len(D),np.nan); lat=lon.copy()
    for x in np.unique(st):
        c=CO.get(chr(x//65536)+chr(x//256%256)+chr(x%256)); w=st==x
        if c: lon[w],lat[w]=np.radians(c[0]),np.arctan2(c[2],c[1])
    ha=2*np.pi*((.7790572732640+1.00273781191135448*(D[:,1]-69e0/86400))%1.)+lon-D[:,8]; sd,cd,sl,cl=np.sin(D[:,9]),np.cos(D[:,9]),np.sin(lat),np.cos(lat); cz=sl*sd+cl*cd*np.cos(ha); D=np.c_[D,np.where(cz>.2,-cl*np.sin(ha)/np.maximum(cz,.2),np.nan),np.where(cz>.2,(sl*cd-cl*sd*np.cos(ha))/np.maximum(cz,.2),np.nan)]   # towards the zenith, times tan z (RA, Dec)
    np.save('clock/rows.npy',D); print(f,len(L),'asteroids',len(D),'nights %.0f s'%(time.time()-t0),'rates RA sd %.1f Dec sd %.1f mas/s'%(D[:,6].std(),D[:,7].std()))
