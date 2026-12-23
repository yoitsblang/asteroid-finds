"""Subtract a star shape from the asteroid in a DECam cutout; measure direction, length and share of the leftover light. usage: decam_measure.py cut.npz"""
import sys,numpy as np
from scipy.ndimage import maximum_filter,shift,gaussian_filter
from scipy.optimize import minimize
z=np.load(sys.argv[1]); C=z['C'].astype(float); X,Y,M=float(z['X']),float(z['Y']),z['M']; bg=np.nanmedian(C); sd=1.4826*np.nanmedian(abs(C-bg)); A=np.nan_to_num(C,nan=bg)-bg; R=30; yy,xx=np.mgrid[-R:R+1,-R:R+1]; rr=np.hypot(xx,yy); sc=3600*np.sqrt(abs(np.linalg.det(M)))
E=np.linalg.solve(M,[1,0]); N=np.linalg.solve(M,[0,1]); E/=np.hypot(*E); N/=np.hypot(*N); th=np.degrees(np.arctan2(xx*E[0]+yy*E[1],xx*N[0]+yy*N[1]))%360
def stamp(x,y):
    i,j=int(round(y)),int(round(x)); s=A[i-R-3:i+R+4,j-R-3:j+R+4]
    if s.shape!=(2*R+7,2*R+7): return None
    w=s*(np.hypot(*np.mgrid[-R-3:R+4,-R-3:R+4])<=4); w=np.clip(w,0,None); q=np.mgrid[-R-3:R+4,-R-3:R+4]
    for _ in range(4): cy,cx=(q[0]*w).sum()/w.sum(),(q[1]*w).sum()/w.sum(); w=np.clip(s*np.exp(-((q[0]-cy)**2+(q[1]-cx)**2)/2/2.5**2),0,None)
    cy,cx=(q[0]*w).sum()/w.sum(),(q[1]*w).sum()/w.sum(); t=shift(s,(-cy,-cx),order=3,mode='nearest')[3:-3,3:-3]; t=t-np.median(t[(rr>18)&(rr<28)]); return t,j+cx,i+cy
g=gaussian_filter(A,1.5); pk=(g==maximum_filter(g,25))&(g>6*sd); P=[]
for i,j in zip(*np.nonzero(pk)):
    if np.hypot(j-X,i-Y)<40: continue
    s=stamp(j,i)
    if s is None: continue
    t,x,y=s; c=t[rr<=5].sum(); f=t[rr<=12].sum()/c; w2=(t*(rr**2)*(rr<=5)).sum()/c; P.append((x,y,c,f,w2,t,t.max()))
T,x0,y0=stamp(X,Y); c0=T[rr<=5].sum(); print('asteroid at %.1f %.1f (predicted %.1f %.1f: off by %.2f" )'%(x0,y0,X,Y,sc*np.hypot(x0-X,y0-Y)),'light in 5 px %.0f, peak %.0f, noise %.1f'%(c0,T.max(),sd))
w=np.array([p[4] for p in P]); cc=np.array([p[2] for p in P]); core=np.median(w[cc>.5*c0]) if (cc>.5*c0).sum()>3 else np.median(w); S=[p for p in P if p[2]>.4*c0 and p[6]<30000 and abs(p[4]-np.percentile(w[cc>.4*c0],30))<.9]; print('sources',len(P),'bright enough',int((cc>.4*c0).sum()),'used as stars',len(S))
def psf(L): return np.median([p[5]/p[2] for p in L],0)
def wedge(t,rin=6,rout=20,half=22.5):
    ring=(rr>rin)&(rr<=rout); pas=np.arange(0,360,15); return pas,np.array([t[ring&(abs((th-p+180)%360-180)<=half)].sum() for p in pas])
def resid(t,L):
    p=psf(L); best=None
    for dx in np.arange(-.6,.61,.2):
        for dy in np.arange(-.6,.61,.2):
            q=shift(p,(dy,dx),order=3); m=(rr<=4); a=(t[m]*q[m]).sum()/(q[m]**2).sum(); v=((t-a*q)[m]**2).sum()
            if best is None or v<best[0]: best=(v,t-a*q,a,dx,dy)
    return best
v,D,a,dx,dy=resid(T,S); pas,f=wedge(D); n=((rr>6)&(rr<=20)&(abs((th-0+180)%360-180)<=22.5)).sum(); e=sd*np.sqrt(n); k=f.argmax(); u=np.clip(D,0,None)*((rr>6)&(rr<=20)&(abs((th-pas[k]+180)%360-180)<=40)); r2=np.radians(th); ang=np.degrees(np.arctan2((u*np.sin(r2)).sum(),(u*np.cos(r2)).sum()))%360
print('leftover after star shape: strongest direction %d (refined %.0f), %.1f sigma, %.3f of the core light; opposite side %.1f sigma'%(pas[k],ang,(f[k]-np.median(f))/e,(f[k]-np.median(f))/c0,(f[(k+12)%24]-np.median(f))/e)); print(' '.join('%d:%.1f'%(p,q/e) for p,q in zip(pas,f)))
for r1 in range(4,29,3):
    m=(rr>r1)&(rr<=r1+3)&(abs((th-ang+180)%360-180)<=15); print('  %4.1f-%4.1f": %5.1f sigma'%(r1*sc,(r1+3)*sc,D[m].sum()/sd/np.sqrt(m.sum())),end='')
print(); L=[]
for i,p in enumerate(S):
    _,d,_,_,_=resid(p[5],[q for j,q in enumerate(S) if j!=i]); _,h=wedge(d); L.append((h.max()-np.median(h))/p[2])
L=np.sort(L); print('same test on the',len(S),'stars, share of core light:',np.round(L,3)[-12:],'asteroid',round((f[k]-np.median(f))/c0,3)); np.savez(sys.argv[1].replace('.npz','_res.npz'),T=T,D=D,psf=psf(S),sd=sd,ang=ang)
