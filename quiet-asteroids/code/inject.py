"""Fake tails painted into the real asteroid stamps, measured again by the same program: what comes back? Prints only differences, never the signed answer."""
import numpy as np,sys; from tailscore import *; import tails as T
M=np.array([[0,7.3e-5],[-7.3e-5,0]]); sc=3600*7.3e-5
A,S,bad=load(); use=lambda q:q['pk']<100 and q['cov']<.6; rng=np.random.default_rng(1); from scipy.ndimage import gaussian_filter
def tail(h,cy,cx,pa,w,kind):
    yy,xx=np.mgrid[-h:h+1,-h:h+1]; dy,dx=yy-cy,xx-cx; xi,et=M[0,0]*dx+M[0,1]*dy,M[1,0]*dx+M[1,1]*dy; p=np.radians(pa); al=(xi*np.sin(p)+et*np.cos(p))*3600; ac=(xi*np.cos(p)-et*np.sin(p))*3600; rr=np.hypot(al,ac); s=max(w/2.355/1.2,.3)
    t=np.exp(-ac**2/2/s**2)*(al>0)/np.maximum(al,.8)*(al<13) if kind=='narrow' else ((al>0)&(abs(np.degrees(np.arctan2(ac,al)))<25)&(rr<13))/np.maximum(rr,.8)**2
    t=gaussian_filter(t.astype(float),s/sc); return t/t[(rr>=4)&(rr<8)].sum()
rows=[]; n0=0
for q in A:
    z=q['stamp'].astype(float)/1e4*q['tot']; h=(z.shape[0]-1)//2; b=T.measure(np.pad(z,3),h+3+0.,h+3+0.,M,q['anti'],1.)
    if b is None or 'bad' in b: continue
    r={'base':slices(b)[0] if use(b) else None,'q':slices(q)[0] if use(q) else None,'s':slices(q)[1],'pic':q['pic']}
    for kind in ('narrow','fan'):
        t=tail(h,b['Y']-h-3,b['X']-h-3,q['anti'],q['w'],kind)
        for f in (1,2,3,5,10,20):
            c=T.measure(np.pad(z+t*f/100*q['tot'],3),h+3+0.,h+3+0.,M,q['anti'],1.); r[kind,f]=(slices(c)[0] if use(c) else None,c['pk'],abs((c['pkt']+180)%360-180)<45) if c and 'bad' not in c else None
    rows.append(r)
print(len(rows),'stamps; again measured without a tail: difference to the first measurement (percent), median %.3f, 90%% within %.3f'%(np.median([abs(r['base']-r['q']) for r in rows if r['base'] is not None and r['q'] is not None]),np.quantile([abs(r['base']-r['q']) for r in rows if r['base'] is not None and r['q'] is not None],.9)))
R=[r for r in rows if r['base'] is not None]; x=np.array([r['base'] for r in R]); s=np.array([r['s'] for r in R]); pic=np.array([r['pic'] for r in R]); m0,e0,_=mean(x,s,pic)
for kind in ('narrow','fan'):
    for f in (1,2,3,5,10,20):
        d=np.array([r[kind,f][0]-r['base'] if r[kind,f] and r[kind,f][0] is not None else np.nan for r in R]); ok=~np.isnan(d); hit=np.mean([r[kind,f][1]>5 and r[kind,f][2] for r in R if r[kind,f]]); G=[]
        for _ in range(60):
            u=rng.random(len(x))<.05; y=np.where(u&ok,x+np.nan_to_num(d),x); G.append(mean(y,s,pic,n=2)[0]-m0)
        print('%-6s tail with %2d%% of the light between 4 and 8 arcsec: comes back as %+.2f%% (median), seen as a separate light on the right side in %.0f%%; 5%% of asteroids with it raise the mean by %+.3f%%'%(kind,f,np.nanmedian(d),100*hit,np.mean(G)))
print('error of the mean here %.3f%% (%d stamps)'%(e0,len(R)))
