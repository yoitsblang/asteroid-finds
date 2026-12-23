"""g1.py PART OF [SECONDS]: every telescope on the ground since 1993 against the orbit from Gaia alone WITHOUT any drift. Nightly means per telescope and star catalogue, with JPL's catalogue corrections (Eggl and others 2020), and the partials of state and three pushes. night/yNNN_*.npy. Prints scatter only."""
import sys,os,glob,pickle,time,numpy as np; sys.path[:0]=['F:/Yark','F:/Masses']; os.chdir('F:/Masses')
from lfit import *; from pmtest import ang2pix_nest; os.chdir('F:/Yark')
import lfit as _L; NB=int(os.environ.get('NB','250')); TOL=float(os.environ.get('TOL','1e-9')); _top=np.sort(np.argsort(-PGM0)[:NB]); _L.HE=np.ascontiguousarray(HE[:,:,_top]) if HE.shape[2]==len(PGM0) else HE; _L.PIX={int(PNUM[k]):i for i,k in enumerate(_top)}; GMT=PGM0[_top]; HE=None   # the heaviest NB asteroids are enough here
JM=np.array([-1,-2]); CODES='abcdegijlmnopqrtuvwLNQRSUY'
def debias():
    f='debias/bias.npy'
    if not os.path.exists(f): np.save(f,np.loadtxt('debias/bias.dat',comments='!').astype(np.float32).reshape(-1,26,4))
    return np.load(f)
BI=debias(); assert BI.shape==(49152,26,4)
_t=np.loadtxt('debias/tiles.dat',comments='!'); PIXOF=None
def tile(ra,de):
    """row of the correction table: nested or ring order found out from tiles.dat"""
    global PIXOF
    i=ang2pix_nest(64,ra,de)
    if PIXOF is None:
        c=np.degrees(_t[:,-2:]); k=ang2pix_nest(64,c[:,0],c[:,1]); PIXOF=np.empty(49152,int); PIXOF[k]=np.arange(49152); assert len(np.unique(k))==49152
    return PIXOF[i]
@nb.njit(cache=True)
def stat(jd,tt,lo,rc,rs,CC,INIT,LEN,DEG,O):
    a=np.pi/180/3600; P=np.zeros((11,3)); V=np.zeros((11,3))
    for i in range(len(jd)):
        T=(tt[i]-2451545)/36525; ze=(2.650545+2306.083227*T+.2988499*T*T)*a; z=(-2.650545+2306.077181*T+1.0927348*T*T)*a; th=(2004.191903*T-.4294934*T*T)*a
        Om=np.radians(125.04452-1934.136261*T); L=np.radians(280.4665+36000.7698*T); e0=(84381.406-46.836769*T)*a; dp=(-17.2064*np.sin(Om)-1.3171*np.sin(2*L))*a
        g=2*np.pi*((.7790572732640+1.00273781191135448*(jd[i]-2451545))%1.)+(.014506+4612.156534*T+1.3915817*T*T)*a+dp*np.cos(e0)+lo[i]
        x=rc[i]*np.cos(g); y=rc[i]*np.sin(g); w=rs[i]        # equator of date -> J2000: transpose of R3(-z)R2(th)R3(-ze)
        c,s=np.cos(z),np.sin(z); x1=c*x+s*y; y1=-s*x+c*y; c,s=np.cos(th),np.sin(th); x2=c*x1+s*w; w2=-s*x1+c*w; c,s=np.cos(ze),np.sin(ze); x3=c*x2+s*y1; y3=-s*x2+c*y1
        planets(tt[i],CC,INIT,LEN,DEG,P,V); k=6378.137/149597870.7; O[i,0]=P[3,0]+k*x3; O[i,1]=P[3,1]+k*y3; O[i,2]=P[3,2]+k*w2
@nb.njit(cache=True)
def sun(t,CC,INIT,LEN,DEG,S):
    p=np.zeros(3); v=np.zeros(3)
    for i in range(len(t)):
        cheb(0,t[i],CC,INIT,LEN,DEG,p,v)
        for q in range(3): S[i,q]=p[q]
@nb.njit(cache=True)
def resid(X,P,O,S,ra,de,g1,R,H):
    M=np.pi/180/3.6e6
    for i in range(len(ra)):
        d=X[i]-O[i]; D=np.sqrt((d**2).sum()); u=d/D; E=O[i]-S[i]; e=np.sqrt((E**2).sum()); eh=E/e; q=X[i]-S[i]; q=q/np.sqrt((q**2).sum()); f1=g1/e/(1+(q*eh).sum())*((u*q).sum()*eh-(eh*u).sum()*q); f2=g1/e/(1+(u*eh).sum())*(eh-(eh*u).sum()*u); u=u+f1-f2
        a=np.radians(ra[i]); b=np.radians(de[i]); sa,ca,sb,cb=np.sin(a),np.cos(a),np.sin(b),np.cos(b); U=np.array([cb*ca,cb*sa,sb]); ea=np.array([-sa,ca,0.]); ed=np.array([-sb*ca,-sb*sa,cb]); w=(U-u)/M; R[i,0]=(w*ea).sum(); R[i,1]=(w*ed).sum()
        for k in range(P.shape[1]): H[i,0,k]=(P[i,k]*ea).sum()/D/M; H[i,1,k]=(P[i,k]*ed).sum()/D/M
CAL=pickle.load(open('F:/Masses/cal.pkl','rb')); PMB=np.zeros((3072,2)); _m=np.genfromtxt('F:/Masses/pmbig_14_18.csv',delimiter=',',names=True); PMB[_m['hp'].astype(int)]=np.c_[_m['a'],_m['d']]; CI={ord('U'):1,ord('V'):2,ord('W'):3,ord('X'):3}; LAG={}
for (_s,_c,_y),_v in CAL.items():
    if _c in (1,2,3): LAG[(ord(_s[0])*65536+ord(_s[1])*256+ord(_s[2]))*100000+_c*10000+_y]=_v[0]
_k=np.array(sorted(LAG)); _l=np.array([LAG[x] for x in _k])
def starlag(a):
    """error made by telescopes that leave the stars where they stood years ago (F:/Masses/cal.pkl): minus lag times the mean star motion there"""
    c=np.zeros(256,np.int64); [c.__setitem__(k,v) for k,v in CI.items()]; c=c[a['cat']]; y=np.floor(2000+(a['t']-2451544.5)/365.25).astype(np.int64); q=a['st'].astype(np.int64)*100000+c*10000+y; j=np.clip(np.searchsorted(_k,q),0,len(_k)-1); L=np.where((_k[j]==q)&(c>0),_l[j],0.); L=np.where(L==0,np.where((c==2)&np.isin(a['st'],[ord(x[0])*65536+ord(x[1])*256+ord(x[2]) for x in ('T05','T08','M22','W68','R17')]),y+.5-2015.5,0.),L); return (-L[:,None]*PMB[ang2pix_nest(16,a['ra'],a['de'])]).astype(np.float32)
def prep(a,CO_):
    """times, observer places and catalogue corrections of a chunk"""
    st=a['st']; u,ix=np.unique(st,return_inverse=True); C=np.array([CO_.get(chr(x//65536)+chr(x//256%256)+chr(x%256),(np.nan,)*3) for x in u]); C=C[ix]; ok=np.isfinite(C[:,0])&(a['dg']>=2)&(a['t']>TR-4500*HS+30)&(abs(C[:,1])+abs(C[:,2])>.1); a,C=a[ok],C[ok]; jd=a['t']; tt=jd+np.select([jd>2457754.5,jd>2457204.5,jd>2456109.5,jd>2454832.5,jd>2453736.5,jd>2451179.5,jd>2450630.5,jd>2450083.5,jd>2449534.5,jd>2449169.5],[69.184,68.184,67.184,66.184,65.184,64.184,63.184,62.184,61.184,60.184],59.184)/86400
    O=np.zeros((len(a),3)); stat(jd,tt,np.radians(C[:,0]),C[:,1],C[:,2],CC,INIT,LEN,DEG,O); lut=np.full(256,-1); lut[[ord(c) for c in CODES]]=np.arange(26); c=lut[a['cat']]; b=np.zeros((len(a),2),np.float32); w=c>=0; y=(jd[w]-2451545)/365.25
    B=BI[tile(a['ra'][w],a['de'][w]),c[w]]; b[w]=np.c_[B[:,0]*1000+y*B[:,2],B[:,1]*1000+y*B[:,3]]; b+=starlag(a); return a,tt,O,b,np.floor(jd+C[:,0]/360)
def nightly(A,t,r,h,nt):
    """nightly means per telescope and star catalogue"""
    key=A['st'].astype(np.int64)*256+A['cat']; o=np.lexsort((nt,key)); key,nt,r,h,t=key[o],nt[o],r[o],h[o],t[o]; c=np.r_[0,np.nonzero(np.diff(key)|(np.diff(nt)!=0))[0]+1,len(nt)]; k=np.diff(c); i=np.repeat(np.arange(len(k)),k)
    if (k>=3).any():   # one far reading in a night of three or more is dropped
        m=np.array([np.median(r[x:y],0) for x,y in zip(c,c[1:])]); far=(abs(r-m[i])>1200).any(1)&(k[i]>=3); f=~far; k=np.bincount(i[f],minlength=len(k)); i,r,h,t=i[f],r[f],h[f],t[f]
    av=lambda x:np.bincount(i,x,len(k))/k; hd=key[c[:-1]]; out=np.empty((len(k),24),np.float32); out[:,0]=av(t)-2451545; out[:,1]=hd//256; out[:,2]=hd%256; out[:,3]=k; out[:,4]=av(r[:,0]); out[:,5]=av(r[:,1])
    for j in range(9): out[:,6+j]=av(h[:,0,j]); out[:,15+j]=av(h[:,1,j])
    return out
DX={}   # shift of the reference orbit against the Gaia orbit, where one was needed
def one(n,q,H,a,tt,O,b,nt):
    """returns nightly rows: t, station, catalogue, count, residual RA Dec (mas, corrected), 18 partials"""
    R=q['R']; d,*_=np.linalg.lstsq(R[:,:6]/(sc:=np.abs(R[:,:6]).max(0)),R[:,9]+R[:,6]*q['A2'],rcond=None); d=d/sc; z=Test.__new__(Test); z.n=n; z.t0=q['t0']; z.x=q['x']+d[:3]; z.v=q['v']+d[3:6]; z.A2=0.; z.D=q['D']; z.T=np.array([min(tt.min(),z.t0-5),max(tt.max(),z.t0+5)]); z.rT=np.zeros(0); z.integrate(GMT,JM,tol=TOL)
    tau=np.full(len(tt),.01)
    for _ in range(3): X,V,P=z.at(tt-tau); tau=np.linalg.norm(X-O,axis=1)/173.1446326846693
    S=np.zeros_like(O); sun(tt,CC,INIT,LEN,DEG,S); r=np.zeros((len(tt),2)); h=np.zeros((len(tt),2,9)); resid(X,P,O,S,a['ra'],a['de'],2*GMP[0]/C2,r,h); r-=b
    DX[n]=None; dx=np.zeros(6)   # few Gaia transits: the orbit can miss old positions by minutes of arc; then it is first brought to the ground positions (plain robust fit)
    for _p in range(8):
        if np.percentile(np.abs(r),90)<2000: break
        rr=np.r_[r[:,0],r[:,1]]; hh=np.r_[h[:,0,:6],h[:,1,:6]]; w_=np.ones(len(rr)); sh=np.sqrt((hh**2).mean(0))
        for _ in range(15): x=np.linalg.lstsq(hh/sh*w_[:,None],rr*w_,rcond=1e-13)[0]/sh; e_=rr-hh@x; sg=max(200.,1.48*np.median(abs(e_))); w_=1/np.sqrt(1+(e_/(2*sg))**2)
        dx+=x; z.x=z.x+x[:3]; z.v=z.v+x[3:6]; z.integrate(GMT,JM,tol=TOL); tau=np.full(len(tt),.01)
        for _ in range(3): X,V,P=z.at(tt-tau); tau=np.linalg.norm(X-O,axis=1)/173.1446326846693
        r=np.zeros((len(tt),2)); h=np.zeros((len(tt),2,9)); resid(X,P,O,S,a['ra'],a['de'],2*GMP[0]/C2,r,h); r-=b; DX[n]=dx.copy()
    g=(abs(r)<2500).all(1); 
    if g.sum()<3: return None,g.mean()
    out=nightly(a[g],tt[g],r[g],h[g],nt[g])
    return out,g.mean()
if __name__=='__main__':
    part,of=int(sys.argv[1]),int(sys.argv[2]); lim=float(sys.argv[3]) if len(sys.argv)>3 else 1e9; os.makedirs('night',exist_ok=True); t0=time.time(); mm={}
    import json; IX={int(r[0]):r[1:].tolist() for r in np.load('gidx.npy')}; GF=json.load(open('gidx.json'))
    def rows(n):
        if n not in IX: return None
        c,i,e=IX[n]
        if c not in mm: mm[c]=np.load(GF[c],mmap_mode='r')
        return np.array(mm[c][i:e])
    while time.time()-t0<lim:
        F=[f for f in sorted(glob.glob('out/['+os.environ.get('TAGS','hsyz')+'][0-9]*.pkl')) if int(f[-7:-4])%of==part and not os.path.exists('night/'+os.path.basename(f)[:-4]+'.pkl')]
        if not F:
            if os.path.exists('drift.done'): break
            time.sleep(20); continue
        f=F[0]; Q=pickle.load(open(f,'rb')); L=[]; t1=time.time()
        for n in sorted(Q):
            r=rows(n)
            if r is not None and len(r): L.append((n,r))
            if lim<200 and len(L)>=60: break
        A=np.concatenate([r for _,r in L]); a,tt,O,b,nt=prep(A,CO); u,i=np.unique(a['n'],return_index=True); e=np.r_[i[1:],len(a)]; N={}; bad=0; gs=[]
        for n,x,y in zip(u.tolist(),i,e):
            try: o,g=one(n,Q[n],None,a[x:y],tt[x:y],O[x:y],b[x:y],nt[x:y]); gs.append(g)
            except Exception as E_: bad+=1; print(n,repr(E_)[:100]) if bad<4 else 0; continue
            if o is not None: N[n]=o
        out='night/'+os.path.basename(f)[:-4]+'.pkl' if lim>=200 else 'night_test.pkl'; pickle.dump(N,open(out+'.tmp','wb')); np.save(out[:-4]+'_d.npy',np.array([[n,*DX[n]] for n in N if DX.get(n) is not None],float).reshape(-1,7)); os.replace(out+'.tmp',out); Z=np.concatenate(list(N.values())); print(f,len(N),'asteroids',len(a),'positions',len(Z),'nights, bad',bad,'helped',sum(DX.get(n) is not None for n in N),'kept share %.3f'%np.mean(gs),'spread RA Dec %.0f %.0f mas'%tuple(np.percentile(abs(Z[:,4:6]),68,axis=0)),'%.0f s'%(time.time()-t1),flush=True)
        if lim<200: break
