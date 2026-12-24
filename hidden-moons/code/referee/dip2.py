from dip1 import *
from geo2 import *
import json
from scipy.optimize import least_squares
d={x['n']:x for x in json.load(open('F:/Moons/ps1_cv.json'))}[2786]; pole=np.array(d['pole']); pole/=np.linalg.norm(pole); f0=1/d['P']
jd=2459600+np.arange(7,37,.05); A,E=geom(2786,jd); De=A-E; lt=np.linalg.norm(De,axis=1)*.0057755183
def ev(P0,pole):
    h=np.eye(3)[np.argmin(abs(pole))]; a=np.cross(pole,h); a/=np.linalg.norm(a); b=np.cross(pole,a); o={}
    for nm,W in (('sight',De),('shadow',A)):
        U=-W/np.linalg.norm(W,axis=1)[:,None]; lat=np.degrees(np.arcsin(U@pole)); lon=np.unwrap(np.arctan2(U@b,U@a)); ph=(jd-lt)/P0-lon/2/np.pi; k=np.arange(np.ceil(ph[0]),np.floor(ph[-1])+1); T=np.interp(k,ph,jd); o[nm]=(np.diff(T),lat[[0,300,-1]],1/np.polyfit(jd,ph,1)[0],lon)
    return o
o=ev(d['P'],pole); 
for k,v in o.items(): print('circular Gaia orbit,',k,': apparent period mean over the sector %.4f d, spacings'%v[2],np.round(v[0],3),'latitude of the direction in the orbit',np.round(v[1],1))
off=(o['shadow'][3]-o['sight'][3])/2/np.pi*d['P']; print('shadow against sight, time offset (d) at start, middle, end:',np.round((off-np.round(np.mean(off)/d['P'])*d['P'])[[0,150,300,450,-1]],3))
rng=np.random.default_rng(0); q=[]
for _ in range(300): p=pole+rng.normal(size=3)*np.radians(8); p/=np.linalg.norm(p); q.append(ev(d['P'],p)['sight'][2])
print('apparent period (sight) with pole uncertain by 8 deg: %.4f +- %.4f'%(np.mean(q),np.std(q)))
# dip centres: least squares of a smooth-edged box in my cleaned curve
t,y,N,B,L=raw('2786_48_1_4'); f,e,s,x=clean(t,y,N,B,24/2.911,8,2.); ok=N<3*np.median(N); 
mask=np.zeros(len(t),bool)
for c in (610.547,614.976,616.863,621.312,627.63,629.511,633.97,635.82): mask|=abs(t-c)<.1
f,e,s,x=clean(t,y,N,B,24/2.911,8,2.5,mask=mask); print('dips masked in the fit; noise per point %.4f'%s)
def shape(p,t): c,w,dp=p; return -dp*.5*(np.tanh((t-c+w/2)/.012)-np.tanh((t-c-w/2)/.012))
R=[]
for c in (608.655,610.547,614.976,616.863,621.312,627.63,629.511,633.97,635.82):
    w=abs(t-c)<.35; 
    if (abs(t-c)<.06).sum()<6: print(c,'no data',(abs(t-c)<.06).sum()); continue
    best=None
    for c0 in np.arange(c-.1,c+.101,.02):
        for w0 in (.06,.12):
            r=least_squares(lambda p:shape(p,t[w])-e[w],[c0,w0,.05],loss='soft_l1',f_scale=2.5*s,bounds=([c-.13,.03,-.2],[c+.13,.25,.3]))
            if best is None or r.cost<best.cost: best=r
    J=best.jac; cov=np.linalg.pinv(J.T@J)*s*s; b=[]
    for _ in range(25):
        res=e[w]-shape(best.x,t[w]); bl=np.arange(len(res))//6; u=rng.permutation(bl.max()+1); rr=np.concatenate([res[bl==i] for i in u]); r=least_squares(lambda p:shape(p,t[w])-(shape(best.x,t[w])+rr),best.x,loss='soft_l1',f_scale=2.5*s,bounds=([c-.2,.03,-.2],[c+.2,.25,.3])); b.append(r.x)
    b=np.array(b); m=abs(t-c)<.052; R.append((best.x[0],b[:,0].std(),best.x[2],best.x[1],b[:,2].std())); print('%.3f: centre %.3f +- %.3f, width %.3f d +- %.3f, depth %.3f +- %.3f | plain mean in 2.5 h at the predicted time %.3f +- %.3f, noise N ratio %.2f, sky B %.0f'%(c,best.x[0],b[:,0].std(),best.x[1],b[:,1].std(),best.x[2],b[:,2].std(),e[m].mean(),s/np.sqrt(m.sum()),np.median(N[m])/np.median(N),np.median(B[m])))
R=np.array(R); np.save('dips.npy',R)
