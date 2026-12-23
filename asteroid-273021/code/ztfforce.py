"""Forced light of the asteroid in every ZTF cutout. usage: ztfforce.py N -> img/ztfforce_N.csv (flux ratio to the expected brightness V)"""
import sys; sys.path.insert(0,'F:/AsteroidPairs/comet'); n=sys.argv[1]; sys.argv=['x',n,'x','x']; import glob,csv,io,os
from wedge import *; from ztf import eph
OUT=f'img/ztfforce_{n}.csv'; done={}
if os.path.exists(OUT): done={r['file']:r for r in csv.DictReader(open(OUT))}
Fs=[f for f in sorted(glob.glob(f'img/ztf_{n}_2*.fits')) if os.path.basename(f) not in done and os.path.getsize(f)>200000]
if not Fs: print('nothing new'); sys.exit()
jd=lambda d:2400000.5+float((np.datetime64(f'{d[:4]}-{d[4:6]}-{d[6:8]}')-np.datetime64('1858-11-17'))/np.timedelta64(1,'D'))+int(d[8:])/1e6+15/86400
J=np.array([jd(os.path.basename(f).split('_')[2]) for f in Fs]); iso=lambda j:str(np.datetime64('1858-11-17')+np.timedelta64(int(j-2400000.5),'D'))
E_=[]; 
for y in sorted({iso(j)[:4] for j in J}):
    k=[j for j in J if iso(j)[:4]==y]; E_.append(eph(n,iso(min(k)-1),iso(max(k)+2),'2h')); time.sleep(1)
E_=np.concatenate(E_)
def cat(ra,de):
    u=f'https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/mean.csv?ra={ra:.4f}&dec={de:.4f}&radius=0.075&nDetections.gte=3&columns=[raMean,decMean,gMeanPSFMag,rMeanPSFMag,iMeanPSFMag,rMeanKronMag]&pagesize=5000'
    for k in range(4):
        try: return list(csv.DictReader(io.StringIO(urllib.request.urlopen(u,timeout=60).read().decode())))
        except Exception: time.sleep(2)
    return []
def one(a):
    f,j=a
    try:
        ra,de,V=(np.interp(j,E_[:,0],E_[:,k]) for k in (1,2,3)); H,A=fits(open(f,'rb').read()); X,Y,M=pix(H,ra,de); A=A.astype(float); A[~np.isfinite(A)]=np.nan
        if not (16<X<A.shape[1]-16 and 16<Y<A.shape[0]-16): return None
        b=H['FILTER'].strip()[-1]; yy,xx=np.mgrid[:A.shape[0],:A.shape[1]]; bg=np.nanmedian(A); see=float(H['SEEING']); R=max(2.,1.0*see)
        def ap(x,y):
            i0,j0=int(round(y)),int(round(x)); s=np.s_[max(0,i0-16):i0+17,max(0,j0-16):j0+17]; r=np.hypot(xx[s]-x,yy[s]-y); q=A[s]; k=(r>8)&(r<15); l=np.nanmedian(q[k]); sd=1.4826*np.nanmedian(abs(q[k]-l)); w=np.clip(R+.5-r,0,1); return ((q-l)*w).sum(),w.sum(),sd,r,q-l
        def cen(x,y):
            for _ in range(5):
                i0,j0=int(round(y)),int(round(x)); s=np.s_[i0-4:i0+5,j0-4:j0+5]; r=np.hypot(xx[s]-x,yy[s]-y); w=np.clip(A[s]-bg,0,None)*(r<3); x,y=(w*xx[s]).sum()/w.sum(),(w*yy[s]).sum()/w.sum()
            return x,y
        Z=[]; near=[]; sh=[]
        for r in cat(ra,de):
            m=float(r[b+'MeanPSFMag']); g,rr_,ii=float(r['gMeanPSFMag']),float(r['rMeanPSFMag']),float(r['iMeanPSFMag']); x,y,_=pix(H,float(r['raMean']),float(r['decMean'])); dd=np.hypot(x-X,y-Y); mm=min([v for v in (g,rr_,ii) if v>0] or [99])
            if dd<9 and mm<21.5: near.append((round(float(dd)*1.012,1),round(mm,1)))
            if 15.5<m<19 and abs(rr_-float(r['rMeanKronMag']))<.1 and .1<g-rr_<1.2 and 18<x<A.shape[1]-18 and 18<y<A.shape[0]-18 and dd>20:
                cx,cy=cen(x,y); q=ap(cx,cy)
                if q[0]>0 and np.hypot(cx-x,cy-y)<2: Z.append(m+2.5*np.log10(q[0])); sh.append((cx-x,cy-y))
        if len(Z)<4: return None
        z=float(np.median(Z)); sx,sy=np.median(sh,0); fl,na,sd,_,_=ap(X+sx,Y+sy); un=10**(-.4*(V-z)); cx,cy=cen(X+sx,Y+sy)
        # noise from the same circle put on blank sky around the asteroid
        S=[]
        for t in np.linspace(0,2*np.pi,24,endpoint=False):
            for d in (14,22): 
                q=ap(X+sx+d*np.cos(t),Y+sy+d*np.sin(t))[0]
                if np.isfinite(q): S.append(q)
        S=np.array(S); e=1.4826*np.median(abs(S-np.median(S)))
        return dict(file=os.path.basename(f),date=iso(j),jd='%.4f'%j,band=b,ratio='%.3f'%(fl/un),err='%.3f'%(max(e,sd*na**.5)/un),V='%.3f'%V,dx='%.2f'%(cx-X-sx),dy='%.2f'%(cy-Y-sy),stars=len(Z),zscat='%.3f'%(1.4826*np.median(abs(np.array(Z)-z))),seeing='%.2f'%see,near=' '.join(f'{p[0]}/{p[1]}' for p in sorted(near)))
    except Exception as ex: print('FAIL',f,repr(ex)[:90]); return None
with cf.ThreadPoolExecutor(3) as p: N=[r for r in p.map(one,zip(Fs,J)) if r]
K=['file','date','jd','band','ratio','err','V','dx','dy','stars','zscat','seeing','near']; A_=sorted(list(done.values())+N,key=lambda r:r['file']); w=csv.DictWriter(open(OUT,'w',newline=''),K); w.writeheader(); w.writerows(A_); print('measured',len(N),'of',len(Fs))
