# Follow an asteroid through TESS full-frame images, reading only the pixels needed from the public image stacks.
import numpy as np,urllib.request,urllib.parse,re,time,os,pickle,sys
from concurrent.futures import ThreadPoolExecutor
from numba import njit
H='F:/AsteroidPairs/tess/head/'; os.makedirs(H,exist_ok=True)
def get(u,a=None,b=None,n=5):
    for t in range(n):
        try:
            q=urllib.request.Request(u,headers={} if a is None else {'Range':f'bytes={a}-{b-1}'}); d=urllib.request.urlopen(q,timeout=180).read()
            if a is None or len(d)==b-a: return d
        except Exception as e:
            err=e
            if '404' in str(e) or '403' in str(e): raise
        time.sleep(2*(t+1))
    raise IOError(u)
def cards(b):
    h={}; o=0
    while True:
        s=b[o:o+80].decode('latin1'); o+=80
        if s[:3]=='END': break
        if s[8:10]=='= ':
            v=s[10:]; v=v.split("'")[1].strip() if v.strip().startswith("'") else v.split('/')[0].strip(); h[s[:8].strip()]=v
    return h,-(-o//2880)*2880
class Cube:
    def __init__(c,s,cam,ccd):
        c.u=f'https://stpubdata.s3.amazonaws.com/tess/public/mast/tess-s{s:04d}-{cam}-{ccd}-cube.fits'; f=H+f'{s}_{cam}_{ccd}.pkl'
        if os.path.exists(f): c.__dict__.update(pickle.load(open(f,'rb'))); return
        b=get(c.u,0,57600); _,o=cards(b); h,k=cards(b[o:]); c.off=o+k; c.nf,c.nc,c.nr=(int(h['NAXIS%d'%i]) for i in(2,3,4)); assert int(h['NAXIS1'])==2
        d=c.off+-(-8*c.nf*c.nc*c.nr//2880)*2880; b=get(c.u,d,d+288000); h,k=cards(b); w,n=int(h['NAXIS1']),int(h['NAXIS2']); T=get(c.u,d+k,d+k+w*n); dt=[]
        for i in range(1,int(h['TFIELDS'])+1):
            m=re.match(r'(\d*)([A-Z])',h[f'TFORM{i}']); r=int(m[1] or 1); dt.append((h[f'TTYPE{i}'],{'A':'S%d'%max(r,1),'D':'>f8','E':'>f4','J':'>i4','K':'>i8','I':'>i2','L':'S1','B':'u1'}[m[2]]))
        A=np.frombuffer(T,dtype=np.dtype(dt)); 
        g=lambda k:A[k].astype(float) if A[k].dtype.kind!='S' else np.array([float(x or b'nan') for x in A[k]])
        c.names=list(A.dtype.names); c.t0,c.t1=g('TSTART'),g('TSTOP'); c.q=g('DQUALITY') if 'DQUALITY' in c.names else np.zeros(n); c.bc=g('BARYCORR') if 'BARYCORR' in c.names else np.zeros(n)
        i=n//2; c.w={k:float(A[k][i]) for k in c.names if re.match(r'(CRPIX|CRVAL|CD\d_|A_|B_|AP_|BP_)',k) and A[k].dtype.kind in 'fi'}; pickle.dump(c.__dict__,open(f,'wb'))
    def px(c,ra,de):
        w=c.w; r0,d0=np.radians(w['CRVAL1']),np.radians(w['CRVAL2']); a,d=np.radians(ra),np.radians(de); k=np.sin(d0)*np.sin(d)+np.cos(d0)*np.cos(d)*np.cos(a-r0)
        xi=np.degrees(np.cos(d)*np.sin(a-r0)/k); et=np.degrees((np.cos(d0)*np.sin(d)-np.sin(d0)*np.cos(d)*np.cos(a-r0))/k); M=np.linalg.inv(np.array([[w['CD1_1'],w['CD1_2']],[w['CD2_1'],w['CD2_2']]])); U,V=M[0,0]*xi+M[0,1]*et,M[1,0]*xi+M[1,1]*et; u,v=U.copy(),V.copy()
        P=lambda p,u,v:sum(x*u**int(k.split('_')[1])*v**int(k.split('_')[2]) for k,x in w.items() if re.match(p+r'_\d_\d$',k))
        for _ in range(12): u,v=U-P('A',u,v),V-P('B',u,v)
        return u+w['CRPIX1']-1,v+w['CRPIX2']-1   # zero-based column,row
def horizons(n,j0,j1,step='30m'):
    q={'format':'text','COMMAND':f"'{n};'" if str(n).isdigit() else f"'DES={n};'",'CENTER':"'500@-95'",'START_TIME':f"'JD{j0:.4f}'",'STOP_TIME':f"'JD{j1:.4f}'",'STEP_SIZE':f"'{step}'",'QUANTITIES':"'1,9,20'",'ANG_FORMAT':'DEG','CSV_FORMAT':'YES','CAL_FORMAT':'JD','EPHEM_TYPE':'OBSERVER','EXTRA_PREC':'YES'}
    t=get('https://ssd.jpl.nasa.gov/api/horizons.api?'+urllib.parse.urlencode(q)).decode(); b=t[t.find('$$SOE')+5:t.find('$$EOE')].strip().split('\n')
    if '$$SOE' not in t: raise ValueError(t[-300:])
    R=[]
    for l in b:
        x=[y.strip() for y in l.split(',')]; R.append((float(x[0]),float(x[3]),float(x[4]),float(x[5]) if x[5] not in('n.a.','') else np.nan,float(x[7])))
    return np.array(R).T
@njit(cache=True)
def phot(P,ix,x,y,w1,w2,hw,r1,ok,psf2):
    nf=len(x); F=np.full(nf,np.nan); N=np.full(nf,np.nan); B=np.full(nf,np.nan); K=2*hw+1; D=np.empty(K*K); G=np.empty(K*K); T=np.empty(K*K); buf=np.empty(2*(w2-w1)+2)
    for f in range(nf):
        if not ok[f]: continue
        cx,cy=int(np.floor(x[f]+.5)),int(np.floor(y[f]+.5)); m=0; bad=False
        for j in range(-hw,hw+1):
            for i in range(-hw,hw+1):
                r,c=cy+j,cx+i
                if r<0 or c<0 or r>=ix.shape[0] or c>=ix.shape[1] or ix[r,c]<0: bad=True; break
                p=ix[r,c]; k=0
                for g in range(max(0,f-w2),max(0,f-w1)):
                    if ok[g] and P[p,g]==P[p,g]: buf[k]=P[p,g]; k+=1
                na=k
                for g in range(min(nf,f+w1),min(nf,f+w2)):
                    if ok[g] and P[p,g]==P[p,g]: buf[k]=P[p,g]; k+=1
                if k<12: bad=True; break
                t=np.median(buf[:k]) if na<6 or k-na<6 else .5*(np.median(buf[:na])+np.median(buf[na:k])); T[m]=t; D[m]=P[p,f]-t
                d2=(c-x[f])**2+(r-y[f])**2; G[m]=np.exp(-d2/(2*psf2)); m+=1
            if bad: break
        if bad: continue
        far=np.empty(m); k=0
        for q in range(m):
            if G[q]<.01: far[k]=D[q]; k+=1
        b0=np.median(far[:k]); s=1.4826*np.median(np.abs(far[:k]-b0)); a=0.; e=0.; bb=0.
        for q in range(m):
            if G[q]>=.03: a+=G[q]*(D[q]-b0); e+=G[q]**2; bb=max(bb,T[q])
        F[f]=a/e*2*np.pi*psf2; N[f]=s; B[f]=bb
    return F,N,B
def curve(n,s,cam,ccd,hw=5,verbose=True,off=(0,0),cap=.7):
    c=Cube(s,cam,ccd); t=(c.t0+c.t1)/2; ok=np.isfinite(t)&(c.q==0); tt=np.interp(np.arange(len(t)),np.where(np.isfinite(t)&(t>0))[0],t[np.isfinite(t)&(t>0)]); jd=tt-np.nan_to_num(c.bc)+2457000-69.18/86400
    E=horizons(n,jd[0]-.05,jd[-1]+.05); I=lambda k:np.interp(jd,E[0],E[k]); x,y=c.px(I(1),I(2)); x=x+off[0]; y=y+off[1]; ins=(x>hw+45)&(x<c.nc-hw-48)&(y>hw+2)&(y<c.nr-hw-34)
    if ins.sum()<200: return None
    f0,f1=np.where(ins)[0][[0,-1]]; sp=np.hypot(x[f1]-x[f0],y[f1]-y[f0])*(2*hw+1)*1.35*c.nf*8/1e9
    if sp>cap:
        k=int((f1-f0)*cap/sp); m=int(np.nanargmin(np.where(ins,I(3),99))); f0=int(np.clip(m-k//2,f0,max(f0,f1-k))); f1=min(f1,f0+k)
    X,Y=x[f0:f1+1],y[f0:f1+1]; ext={}
    for a,b in {(int(np.floor(p+.5)),int(np.floor(q+.5))) for p,q in zip(X,Y)}:
        for r in range(b-hw,b+hw+1): l=ext.setdefault(r,[a-hw,a+hw]); l[0]=min(l[0],a-hw); l[1]=max(l[1],a+hw)
    np_=sum(b-a+1 for a,b in ext.values()); 
    if verbose: print(n,s,cam,ccd,'V %.1f-%.1f'%(np.nanmin(I(3)[ins]),np.nanmax(I(3)[ins])),'frames',f1-f0+1,'pixels',np_,'%.2f GB'%(np_*c.nf*8/1e9),flush=True)
    r0,c0=min(ext),min(a for a,b in ext.values()); ix=np.full((max(ext)-r0+1,max(b for a,b in ext.values())-c0+1),-1,np.int64); P=np.empty((np_,f1-f0+1),np.float32); k=0; J=[]
    for r,(a,b) in sorted(ext.items()):
        ix[r-r0,a-c0:b+1-c0]=np.arange(k,k+b-a+1)
        for z in range(a,b+1,120): J.append((r,z,min(b+1,z+120),k+z-a))
        k+=b-a+1
    def job(j):
        r,a,b,k=j; o=c.off+8*c.nf*(r*c.nc+a); P[k:k+b-a]=np.frombuffer(get(c.u,o,o+8*c.nf*(b-a)),'>f4').reshape(b-a,c.nf,2)[:,f0:f1+1,0]
    with ThreadPoolExecutor(6) as ex: list(ex.map(job,J))
    T=tt[f0:f1+1]; v=np.median(np.hypot(np.diff(X),np.diff(Y))/np.diff(T)); dt=np.median(np.diff(T)); w1=int(np.ceil(4.5/v/dt)); w2=w1+max(8,int(.2/dt)); F,N,B=phot(P,ix,X-c0,Y-r0,w1,w2,hw,0,ok[f0:f1+1],.95**2)
    lt=I(4)[f0:f1+1]*499.004784/86400; return dict(n=n,s=s,cam=cam,ccd=ccd,t=jd[f0:f1+1]-lt,F=F,N=N,B=B,V=I(3)[f0:f1+1],dt=dt,speed=v)
