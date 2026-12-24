"""each claimed curve: raw one-turn means and cleaned means at every half orbit, fold at the full orbit, sky and noise at each passage"""
from dip1 import *
import json,csv
F={z['number']:z for z in json.load(open('F:/Moons/final.json'))}; cwd='F:/Moons/referee'; import os; sys.path.insert(0,'F:/Moons'); os.chdir('F:/Moons'); from lc import LC; os.chdir(cwd)
sp={int(r[0]):abs(float(r[1])) for r in list(csv.reader(open('F:/Yark/dr4spin.csv')))[1:]}
def spin(n):
    try: return float(LC[n]['P'])
    except Exception: return sp.get(n)
def load(f,nh=6,kn=3.,cut=8,maxN=2.5):
    n=int(f.split('_')[0]); t,y,N,B,L=raw(f); h=spin(n); fr=24/h if h and h<16 else 0; f1,e,s,x=clean(t,y,N,B,fr,nh if fr else 0,kn); 
    if fr==0: e=y-np.interp(t,*[np.array(v) for v in zip(*[(c,np.median(y[abs(t-c)<kn/2])) for c in np.arange(t[0],t[-1]+.5,.5) if (abs(t-c)<kn/2).any()])]); s=1.4826*np.median(abs(e))
    return n,t,y,N,B,L,e,s,h
if __name__=='__main__':
    for f in sys.argv[1:]:
        n,t,y,N,B,L,e,s,h=load(f); z=F[n]; P=z['P']; dur=z['D']/(2*np.pi*z['a']/P); T=np.ptp(t); ok=(N<2.5*np.median(N)); print('=== %s V %.1f T %.1f d, P %.4f spin %s h, expected length %.3f d, noise per point %.4f (cadence %.0f min), points %d, bad noise left out %d, points beyond 4.5 s: %d low %d high'%(f,np.median(L['V']),T,P,h,dur,s,np.median(np.diff(t))*1440,len(t),(~ok).sum(),((e<-4.5*s)&ok).sum(),((e>4.5*s)&ok).sum()))
        g=ok&(abs(e)<8*s); tt,ee=t[g],e[g]; w=dur
        # best phase of a comb with half orbit, period free by 0.15 P/T
        best=(0,)
        for u in np.linspace(-.15,.15,7):
            p=P*(1+u*P/T)/2
            for q in np.arange(0,1,.02):
                k=np.round(tt/p-q); i=abs(tt-(k+q)*p)<w/2
                if i.sum()>5: v=-ee[i].sum()/s/np.sqrt(i.sum()); 
                else: continue
                if v>best[0]: best=(v,p,q)
        v,p,q=best; ks=np.arange(np.ceil(t[0]/p-q),np.floor(t[-1]/p-q)+1); print('best half-orbit comb %.1f white sigma, P %.4f'%(v,2*p))
        c,m,nn=boxz(tt,ee,s,w=w,step=w/6,dt=np.median(np.diff(t))); far=np.isfinite(m)&(abs(((c/p-q+.5)%1)-.5)*p>w); sc=np.std(m[far]); print('scatter of box means off the comb %.4f (white %.4f), lowest %.3f highest %.3f'%(sc,s/np.sqrt(np.nanmedian(nn)),np.nanmin(m[far]),np.nanmax(m[far])))
        S=[[],[]]
        for k in ks:
            x0=(k+q)*p; i=abs(tt-x0)<w/2; j=abs(t-x0)<w/2; o=(abs(tt-x0)>w*.7)&(abs(tt-x0)<w*2.2)
            if i.sum()<3: print('   %.3f %s no data (%d)'%(x0,'AB'[int(k)%2],i.sum())); continue
            d=ee[i].mean(); loc=ee[o].mean() if o.sum()>4 else np.nan; S[int(k)%2].append((d,s/np.sqrt(i.sum()))); print('   %.3f %s n%3d depth %+.3f +- %.3f (against its own sides %+.3f) | median instead of mean %+.3f | raw %.3f sides %.3f | noise ratio %.2f sky %.0f (median %.0f)'%(x0,'AB'[int(k)%2],i.sum(),d,s/np.sqrt(i.sum()),d-loc,np.median(ee[i]),y[j].mean(),y[(abs(t-x0)>w*.7)&(abs(t-x0)<w*2.2)].mean() if o.sum() else np.nan,np.median(N[j])/np.median(N),np.median(B[j]),np.median(B)))
        for a,x in zip('AB',S):
            if x: x=np.array(x); W=1/x[:,1]**2; print('  side %s: %d passages, mean %.4f +- %.4f, scatter among them %.4f'%(a,len(x),(W*x[:,0]).sum()/W.sum(),W.sum()**-.5,x[:,0].std()))
        ph=((tt/(2*p)-q/2)%1); b=np.linspace(0,1,25); print('  fold at the full orbit (dips at 0 and .5):',' '.join('%.2f:%+.3f'%((b[i]+b[i+1])/2,ee[(ph>=b[i])&(ph<b[i+1])].mean()) if ((ph>=b[i])&(ph<b[i+1])).sum()>3 else '-' for i in range(24)))
