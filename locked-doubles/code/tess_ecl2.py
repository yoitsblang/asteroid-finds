"""TEST E: ecl2.py N ... : TESS curve against the convex model; extra dips at the two minima"""
import sys; NS=[int(x) for x in sys.argv[1:]]; sys.argv=['x']; sys.path[:0]=['F:/AsteroidPairs/tess','F:/Moons/tess','F:/Lopside']; import os,glob,pickle,json,urllib.parse,importlib.util,numpy as np
from tessast import get
def ld(n,p): s=importlib.util.spec_from_file_location(n,p); m=importlib.util.module_from_spec(s); s.loader.exec_module(m); return m
L_=ld('lopslc','F:/Lopside/lc.py'); 
import csv
from build import spin,facets,A
DIR=os.environ.get('EDIR','lc'); B={l['u']:l for l in pickle.load(open('F:/Lopside/ruleC.pkl','rb'))}
for ff in glob.glob('F:/Lopside/wide/*.pkl'):
    for l in pickle.load(open(ff,'rb')):
        if l['u'] not in B or (l['u'] in B and B[l['u']].get('w') and l['ph'][0]<B[l['u']]['ph'][0]): B[l['u']]=dict(l,w=1)
def vec(n,cen,j0,j1):
    q={'format':'text','COMMAND':f"'{n};'",'CENTER':f"'{cen}'",'EPHEM_TYPE':'VECTORS','REF_PLANE':"'FRAME'",'START_TIME':f"'JD{j0:.4f}'",'STOP_TIME':f"'JD{j1:.4f}'",'STEP_SIZE':"'1d'",'VEC_TABLE':"'1'",'CSV_FORMAT':'YES','OUT_UNITS':"'KM-S'"}
    t=get('https://ssd.jpl.nasa.gov/api/horizons.api?'+urllib.parse.urlencode(q)).decode(); b=t[t.find('$$SOE')+5:t.find('$$EOE')].strip().split('\n'); return np.array([[float(x) for x in (l.split(',')[0:1]+l.split(',')[2:5])] for l in b])
def prep(L):
    t,F,N_,V=(L[k] for k in('t','F','N','V')); g=np.isfinite(F)&np.isfinite(N_); y=F*10**(.4*(V-np.nanmedian(V))); m=np.nanmedian(y[g]); sc=1.4826*np.nanmedian(abs(y[g]-m)); g&=(N_<4*np.nanmedian(N_[g]))&(abs(y-m)<8*sc); t,y,b,s0=t[g],y[g]/m,L['B'][g],N_[g]; q=np.argsort(np.argsort(b))*8//len(b); s=np.empty(len(y))
    for k in range(8): s[q==k]=1.4826*np.median(abs(y[q==k]-np.median(y)))
    return t,y,1/s**2
cache={}
for u in NS:
    l=B[u]; S=pickle.load(open(f'F:/Lopside/{l["src"]}.pkl','rb')); aid=[a for a,n in A.items() if n==u][0]; sp=spin(S[0][(aid,l['model'])]); g=L_.shape(facets(S[1][(aid,l['model'])])); del S; M=L_.frame(sp['lam'],sp['bet'])
    for f in sorted(glob.glob(f'F:/Lopside/tess/{DIR}/{u}_*.pkl')):
        L=pickle.load(open(f,'rb'))
        if L is None: print(u,os.path.basename(f),'not on the chip'); continue
        t,y,w=prep(L); j0,j1=t.min()-1,t.max()+2; s=vec(u,'500@10',j0,j1); o=vec(u,'500@399',j0,j1); un=lambda v:v/np.linalg.norm(v,axis=1)[:,None]; I=lambda v:un(np.c_[[np.interp(t,v[:,0],-un(v[:,1:])[:,k]) for k in range(3)]].T); SS,OO=I(s),I(o); T=t.max()-t.min(); a0=np.radians(sp['phi0'])+2*np.pi*(t-sp['jd0'])/(sp['P']/24); bf=lambda sh:(lambda z:z/np.median(z))(L_.light(*g,L_.turn(M,a0+sh,SS),L_.turn(M,a0+sh,OO),.1)[0])
        K=np.arange(t.min(),t.max()+4,4.); H=np.maximum(0,1-abs(t[:,None]-K)/4)
        SC=[None]
        def fitm(X):
            C=np.c_[H,X]; W=np.sqrt(w)
            for _ in range(5): x=np.linalg.lstsq(C*W[:,None],y*W,rcond=1e-8)[0]; e=y-C@x; z=e*np.sqrt(w); q0=1.4826*np.median(abs(z)); z=z/(SC[0] or q0); W=np.sqrt(w)/np.sqrt(1+(z/3)**2)
            SC[0]=SC[0] or q0
            return x,e,W,(np.log1p((z/3)**2)).sum()
        lim=30 if sp['P']<50 else 60; sh=np.radians(np.arange(-lim,lim+1,5)); Z=[(lambda r:r[3] if r[0][-1]>0 else 1e99)(fitm(bf(z)-1)) for z in sh]; z0=sh[int(np.argmin(Z))]; a=a0+z0; b=bf(z0); ob=np.arctan2(OO@M[:,1],OO@M[:,0])/2/np.pi; q=(a/2/np.pi-ob)%1  # turn seen from the Earth
        x,e,W,_=fitm(b-1); er=1/np.sqrt(np.einsum('i,i->',(W*(b-1-np.average(b-1,weights=W**2)))**2,np.ones(len(t)))); w2=W**2; n=40; bi=(q*n).astype(int)%n; mod=np.array([np.average(b[bi==k]) if (bi==k).any() else np.nan for k in range(n)]); dat=np.array([np.average((e+x[-1]*(b-1))[bi==k],weights=w2[bi==k]) if (bi==k).any() else np.nan for k in range(n)]); eb=np.array([1/np.sqrt(w2[bi==k].sum()) if (bi==k).any() else np.nan for k in range(n)])
        # minima of the model
        i1=np.nanargmin(mod); half=[(i1+n//2+k)%n for k in range(-6,7)]; i2=half[int(np.nanargmin(mod[half]))]
        def dip(c): k=np.zeros(len(t),bool); 
        def D(p1,p2): k=(abs((q-p1+.5)%1-.5)<.04)|(abs((q-p2+.5)%1-.5)<.04); return np.average(e[k],weights=w2[k])-np.average(e[~k],weights=w2[~k]) if k.sum()>5 else np.nan
        p1,p2=(i1+.5)/n,(i2+.5)/n; d0=D(p1,p2); al=np.array([D(p1+z,p2+z) for z in np.arange(200)/200]); lat=lambda v:np.degrees(np.arcsin((v@M[:,2]).mean())); print('%6d %-18s V %.1f days %4.1f turns %4.1f points %5d | latitude Earth %4.0f Sun %4.0f | model swing %.2f, fitted scale %.2f +- %.2f | turned %+.0f deg | bin error %.3f | dip at the minima %+.3f, rank %d of 200 (spread %.3f)'%(u,os.path.basename(f)[:-4],np.nanmedian(L['V']),T,T*24/sp['P'],len(t),lat(OO),lat(SS),2.5*np.log10(np.nanmax(mod)/np.nanmin(mod)),x[-1],er,np.degrees(z0),np.nanmedian(eb),d0,1+(al<d0).sum(),np.nanstd(al)))
        json.dump(dict(mod=mod.tolist(),dat=dat.tolist(),err=eb.tolist(),scale=float(x[-1])),open('F:/Lopside/tess/'+os.path.basename(f)[:-4]+'.json','w'))
