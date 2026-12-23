"""Real pictures for a list of (exposure index, asteroid) pairs. For each: fetch the one chip, cut 160 arcsec, compare the asteroid's light curve outward with the stars of the same picture, smeared by the asteroid's own motion. usage: from pic import get, prof"""
import sys,os,json,time,urllib.request,csv,numpy as np; sys.path.insert(0,'F:/AsteroidPairs/comet'); from decam import *
from scipy.ndimage import shift,gaussian_filter,maximum_filter
EX=list(csv.DictReader(open('F:/HazeHunt/exposures.csv')))
def api(u,d=None,to=90):
    for t in range(4):
        try: r=urllib.request.Request(u,data=json.dumps(d).encode() if d else None,headers={'Content-Type':'application/json','User-Agent':'research-script'}); return urllib.request.urlopen(r,timeout=to).read()
        except Exception as x:
            if t==3: raise
            time.sleep(4+6*t)
def md5(name):
    f=f'F:/HazeHunt/img/{name}.json'
    if not os.path.exists(f): j=json.loads(api('https://astroarchive.noirlab.edu/api/adv_search/find/?limit=20',{'outfields':['md5sum','archive_filename','filesize','proc_type','prod_type'],'search':[['archive_filename',name,'contains']]})); open(f,'w').write(json.dumps(j))
    j=json.load(open(f)); return [q for q in j if isinstance(q,dict) and q.get('archive_filename')]
def get(e,ra,dec,ccd=None,half=800):
    name=EX[e]['exposure']; out=f'F:/HazeHunt/img/{name}_{ra:.4f}_{dec:.4f}.npz'
    if os.path.exists(out): return dict(np.load(out))
    q=md5(name); 
    if not q: raise RuntimeError('not in archive '+name)
    m=q[0]['md5sum']; J=json.loads(api(f'https://astroarchive.noirlab.edu/api/header/{m}/?format=json')); c=[]
    for i,H in enumerate(J):
        if 'CD1_1' not in H or 'CRVAL1' not in H: continue
        X,Y,_=pixel(H,ra,dec); c.append((max(abs(X-1023),abs(Y-2047)/2),i))
    i=min(c)[1]; f=out.replace('.npz','.fz'); open(f,'wb').write(api(f'https://astroarchive.noirlab.edu/api/retrieve/{m}/?hdus=0,{i}',to=600)); z=find(f,ra,dec); os.remove(f)
    if z is None: raise RuntimeError('not on a chip')
    H0,H,A,X,Y,M=z; i,j=int(round(Y)),int(round(X)); y0,x0=max(0,i-half),max(0,j-half); np.savez(out,C=A[y0:i+half+1,x0:j+half+1],X=X-x0,Y=Y-y0,M=M); return dict(np.load(out))
def smear(p,dx,dy,n=9):
    return np.mean([shift(p,(t*dy,t*dx),order=1) for t in np.linspace(-.5,.5,n)],0)
def prof(z,rate,pa,exptime,R=40):
    """rate arcsec/h, pa degrees east of north of the motion. Returns ring excess in percent of the core light, with the scatter among the stars themselves"""
    C=z['C'].astype(float); X,Y,M=float(z['X']),float(z['Y']),z['M']; sc=3600*np.sqrt(abs(np.linalg.det(M))); bg=np.nanmedian(C); A=np.nan_to_num(C,nan=bg)-bg; sd=1.4826*np.nanmedian(abs(C-bg)); yy,xx=np.mgrid[-R:R+1,-R:R+1]; rr=np.hypot(xx,yy)*sc
    E=np.linalg.solve(M,[1,0]); N=np.linalg.solve(M,[0,1]); t=rate*exptime/3600; mv=(np.sin(np.radians(pa))*E+np.cos(np.radians(pa))*N)*t/3600
    def stamp(x,y,r0=2.2):
        i,j=int(round(y)),int(round(x)); s=A[i-R-3:i+R+4,j-R-3:j+R+4]
        if s.shape!=(2*R+7,2*R+7): return None
        q=np.mgrid[-R-3:R+4,-R-3:R+4]; w=np.clip(s,0,None)*(np.hypot(*q)*sc<=r0)
        for _ in range(5):
            if w.sum()<=0: return None
            cy,cx=(q[0]*w).sum()/w.sum(),(q[1]*w).sum()/w.sum(); w=np.clip(s,0,None)*(np.hypot(q[0]-cy,q[1]-cx)*sc<=r0)
        u=shift(s,(-cy,-cx),order=3,mode='nearest')[3:-3,3:-3]; o=u[(rr>7.5)&(rr<10)]; o=o[abs(o-np.median(o))<4*sd]; return u-np.median(o),j+cx,i+cy
    T=stamp(X,Y); T,x0,y0=T; c0=T[rr<2].sum(); g=gaussian_filter(A,1.5); pk=(g==maximum_filter(g,21))&(g>6*sd); S=[]; pts=np.argwhere(pk)
    for i,j in pts:
        if np.hypot(j-X,i-Y)<30 or sum(np.hypot(pts[:,0]-i,pts[:,1]-j)*sc<8)>1: continue
        s=stamp(j,i)
        if s is None: continue
        u=s[0]; f=u[rr<2].sum()
        if f<.35*c0 or u.max()>35000 or C[max(0,i-30):i+31,max(0,j-30):j+31].size==0 or np.isnan(C[max(0,i-30):i+31,max(0,j-30):j+31]).any(): continue
        S.append((u/f,f))
    w=np.array([(u*(rr**2)*(rr<2.5)).sum() for u,f in S]); k=[i for i in range(len(S)) if w[i]<np.percentile(w,25)*1.25]; S=[S[i] for i in k]
    if len(S)<4: return dict(n=len(S))
    P=np.array([smear(u,*mv) for u,f in S]); P=np.array([p/p[rr<2].sum() for p in P]); psf=np.median(P,0); T1=T/c0; ed=[0,.5,1,1.5,2,3,4,5,6,7.5]; out=[]
    for a,b in zip(ed[:-1],ed[1:]):
        m=(rr>=a)&(rr<b); st=[(p-psf)[m].sum()*100 for p in P]; out.append((b,(T1-psf)[m].sum()*100,1.4826*np.median(np.abs(st-np.median(st))),sd*np.sqrt(m.sum())/c0*100))
    return dict(n=len(S),off=float(np.hypot(x0-X,y0-Y)*sc),rings=out,T=T1,psf=psf,D=T1-psf,sd=sd/c0,sc=sc,c0=c0,E=E/np.hypot(*E),N=N/np.hypot(*N),trail=t)
