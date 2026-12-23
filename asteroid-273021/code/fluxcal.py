"""Magnitude of the asteroid in a DECam cutout against Pan-STARRS stars in the same cutout. usage: fluxcal.py cut.npz fz ra dec band"""
import sys; sys.path.insert(0,'F:/AsteroidPairs/comet'); from decam import *; import urllib.request,csv,io
from scipy.ndimage import map_coordinates
fn,fz,ra,dec,band=sys.argv[1],sys.argv[2],float(sys.argv[3]),float(sys.argv[4]),sys.argv[5]
z=np.load(fn); C=z['C'].astype(float); X,Y,M=float(z['X']),float(z['Y']),z['M']; bg=np.nanmedian(C); A=np.nan_to_num(C,nan=bg)-bg; yy,xx=np.mgrid[:A.shape[0],:A.shape[1]]
def ap(x,y,r):
    d=np.hypot(xx-x,yy-y); s=A[(d>25)&(d<40)]; return (A[d<=r]-np.median(s)).sum()
def cen(x,y):
    for _ in range(5):
        d=np.hypot(xx-x,yy-y)<6; w=np.clip(A,0,None)*d; x,y=(w*xx).sum()/w.sum(),(w*yy).sum()/w.sum()
    return x,y
u=f'https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/mean.csv?ra={ra}&dec={dec}&radius=0.045&nDetections.gte=8&columns=[raMean,decMean,gMeanPSFMag,rMeanPSFMag,iMeanPSFMag,iMeanKronMag,rMeanKronMag]'; R=list(csv.DictReader(io.StringIO(urllib.request.urlopen(u,timeout=60).read().decode()))); L=[]
I=np.linalg.inv(M)
for r in R:
    p=float(r[band+'MeanPSFMag']); k=float(r[band+'MeanKronMag'])
    if not(16<p<20.3) or abs(p-k)>.08: continue
    a,b=float(r['raMean']),float(r['decMean']); e=np.array([(a-ra)*np.cos(np.radians(dec)),b-dec]); q=I@e; x,y=X+q[0],Y+q[1]
    if not(45<x<A.shape[1]-45 and 45<y<A.shape[0]-45): continue
    x,y=cen(x,y); f=ap(x,y,9)
    if f>0: L.append((p,p+2.5*np.log10(f),np.hypot(x-X-q[0],y-Y-q[1]),float(r['gMeanPSFMag'])-float(r['rMeanPSFMag'])))
L=np.array(L); L=L[L[:,2]<3]; zp=np.median(L[:,1]); s=1.4826*np.median(abs(L[:,1]-zp)); x,y=cen(X,Y); print(fn,'stars',len(L),'zero %.3f scatter %.3f'%(zp,s)); [print('  radius %.1f": mag %.3f'%(r*.262,zp-2.5*np.log10(ap(x,y,r)))) for r in (6,9,14,20)]
