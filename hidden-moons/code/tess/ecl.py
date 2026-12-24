import sys; sys.path[:0]=['F:/AsteroidPairs/tess','F:/Moons']
from spin import *
import pickle,glob,json,os,re,csv,numpy as np
from lc import LC
d={}
for q in ('ps1_cv.json','ps2_cv.json'):
    if os.path.exists('F:/Moons/'+q): d.update({x['n']:x for x in json.load(open('F:/Moons/'+q))})
sp={int(r[0]):abs(float(r[1])) for r in list(csv.reader(open('F:/Yark/dr4spin.csv')))[1:]}
def prep(L):
    t,F,N_,B,V=(L[k] for k in('t','F','N','B','V')); g=np.isfinite(F)&np.isfinite(N_); y=F*10**(.4*(V-np.nanmedian(V))); m=np.nanmedian(y[g]); sc=1.4826*np.nanmedian(abs(y[g]-m)); g&=(N_<4*np.nanmedian(N_[g]))&(abs(y-m)<8*sc); t,y,B=t[g],y[g]/m,B[g]
    if len(t)<150: return None
    o=np.argsort(t); t,y,B=t[o],y[o],B[o]; q=np.argsort(np.argsort(B))*8//len(B); s=np.empty(len(y))
    for k in range(8): s[q==k]=1.4826*np.median(abs(y[q==k]-np.median(y)))
    return t,y,1/s**2
def despin(t,y,w,P,nh=6,step=1.5):
    """spin waves and a slow curve (knots every 1.5 d) together, robust"""
    K=np.arange(t[0],t[-1]+step,step); S=np.maximum(0,1-abs(t[:,None]-K)/step); b=None
    for f in ([24/P] if np.isscalar(P) else P):
        C=[S]+[np.c_[np.cos(2*np.pi*f*j*t),np.sin(2*np.pi*f*j*t)] for j in range(1,nh+1)]; A=np.concatenate(C,1); g=np.ones(len(t),bool)
        for _ in range(4): W=np.sqrt(w)*g; x=np.linalg.lstsq(A*W[:,None],y*W,rcond=1e-8)[0]; e=y-A@x; g=abs(e)*np.sqrt(w)<4
        c=(np.minimum(e*e*w,16)).sum()
        if b is None or c<b[0]: b=(c,f,e,x)
    return b
def box(t,e,w,P,widths=(.05,.08,.12,.17)):
    """best dip repeating with P: strength (sigma), phase, width (d), depth"""
    best=(0,0,0,0); ph=(t/P)%1; o=np.argsort(ph); p=np.r_[ph[o],ph[o]+1]; W=np.r_[w[o],w[o]]; S=np.r_[(w*e)[o],(w*e)[o]]; cW=np.r_[0,np.cumsum(W)]; cS=np.r_[0,np.cumsum(S)]; tot=w.sum(); m0=(w*e).sum()/tot
    for d_ in widths:
        q=d_/P; st=np.arange(0,1,q/5); a=np.searchsorted(p,st); b=np.searchsorted(p,st+q); ww=cW[b]-cW[a]; ss=cS[b]-cS[a]; ok=ww>0; z=np.zeros(len(st)); z[ok]=-(ss[ok]/ww[ok]-m0)*np.sqrt(ww[ok]); j=z.argmax()
        if z[j]>best[0]: best=(z[j],st[j]+q/2,d_,ss[j]/ww[j]-m0)
    return best
if __name__=='__main__':
    from collections import defaultdict
    H=defaultdict(list)
    for f in glob.glob('lc/*.pkl'): H[int(re.match(r'(\d+)_',os.path.basename(f)).group(1))].append(f)
    rng=np.random.default_rng(1)
    for n,fs in H.items():
        P=d[n]['P']; h=None
        try: h=float(LC[n]['P'])
        except Exception: h=sp.get(n)
        for f in sorted(fs):
            L=pickle.load(open(f,'rb')); q=prep(L) if L is not None else None
            if q is None: continue
            t,y,w=q; T=t[-1]-t[0]
            if h and h<20: fr=24/h+np.linspace(-1.5/T,1.5/T,31); c,fb,e,x=despin(t,y,w,fr)
            else: c,fb,e,x=despin(t,y,w,[1.],nh=0)
            s2=np.median((e*np.sqrt(w))**2)/.4549; w=w/s2; g=abs(e)*np.sqrt(w)<6; t1,e1,w1=t[g],e[g],w[g]; b=box(t1,e1,w1,P); R=np.array([box(t1,e1,w1,p)[0] for p in rng.uniform(.7,1.4,400)*P]); print('%6d %s V~%.1f days %.0f P %.4f spin %s | dip %.1f sigma (random: median %.1f, greatest %.1f, rank %d/400) depth %.3f width %.2f d'%(n,os.path.basename(f)[:-4],np.nanmedian(L['V']),T,P,h,b[0],np.median(R),R.max(),1+(R>=b[0]).sum(),-b[3],b[2]),flush=True)
