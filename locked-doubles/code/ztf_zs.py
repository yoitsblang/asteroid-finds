"""SEARCH ZS (rule in RULES.md): zs.py PART OF ... all downloaded ZTF curves against the one-body model, looking for loss of light in line"""
import sys; PART,OF=int(sys.argv[1]),int(sys.argv[2]); ONLY=[int(x) for x in sys.argv[3:]]; sys.argv=['x']; sys.path[:0]=['F:/Lopside']; import os,glob,pickle,gzip,time,importlib.util,numpy as np
def ld(n,p): s=importlib.util.spec_from_file_location(n,p); m=importlib.util.module_from_spec(s); s.loader.exec_module(m); return m
L_=ld('lopslc','F:/Lopside/lc.py'); from build import spin,facets,A
EP=np.radians(84381.448/3600); E2Q=L_.E2Q
def earth(jd):   # heliocentric, ecliptic J2000, good to about 0.01 degree
    T=(jd-2451545)/36525; g=np.radians(357.52911+35999.05029*T); Lo=280.46646+36000.76983*T-1.3969713*T; C=(1.914602-.004817*T)*np.sin(g)+.019993*np.sin(2*g); lam=np.radians(Lo+C); r=1.000001018*(1-.016708634**2)/(1+.016708634*np.cos(g+np.radians(C))); return np.c_[-r*np.cos(lam),-r*np.sin(lam),0*r]
def kep(el,jd):
    ep,Ma,w,O,i,e,a=el; n=.01720209895/a**1.5; M=np.radians(Ma)+n*(jd-ep); E=M.copy()
    for _ in range(8): E=E-(E-e*np.sin(E)-M)/(1-e*np.cos(E))
    x,y=a*(np.cos(E)-e),a*np.sqrt(1-e*e)*np.sin(E); w,O,i=np.radians([w,O,i]); cw,sw,cO,sO,ci,si=np.cos(w),np.sin(w),np.cos(O),np.sin(O),np.cos(i),np.sin(i); X=(cw*cO-sw*sO*ci)*x+(-sw*cO-cw*sO*ci)*y; Y=(cw*sO+sw*cO*ci)*x+(-sw*sO+cw*cO*ci)*y; Z=sw*si*x+cw*si*y; return np.c_[X,Y,Z]
def elements(need):
    f='F:/Lopside/ztf/el.pkl'
    if os.path.exists(f): return pickle.load(open(f,'rb'))
    def ep(s): c=lambda z:int(z) if z.isdigit() else ord(z)-55; y=100*c(s[0])+int(s[1:3]); m,d=c(s[3]),c(s[4]); a=(14-m)//12; Y=y+4800-a; q=m+12*a-3; return d+(153*q+2)//5+365*Y+Y//4-Y//100+Y//400-32045-.5
    o={}
    for l in gzip.open('F:/AsteroidPairs/data/MPCORB.DAT.gz','rt',encoding='latin1'):
        try: h=float(l[8:13]); v=[ep(l[20:25]),float(l[26:35]),float(l[37:46]),float(l[48:57]),float(l[59:68]),float(l[70:79]),float(l[92:103])]
        except Exception: continue
        c=l[:5]; 
        if l[5:7].strip(): continue
        try: n=int(c) if c.isdigit() else (ord(c[0])-(55 if c[0]<='Z' else 61))*10000+int(c[1:])
        except Exception: continue
        if n in need: o[n]=v
    pickle.dump(o,open(f,'wb')); return o
W_={}
for f in glob.glob('F:/Lopside/wide/*.pkl'):
    for l in pickle.load(open(f,'rb')):
        u=int(l['u'])
        if 10<=l['P']<=200 and (u not in W_ or l['ph'][0]<W_[u]['ph'][0]): W_[u]=l
EL=elements(set(W_)); inv={n:a for a,n in A.items()}
if os.path.exists('F:/Lopside/ztf/el_big.pkl') and any(u not in EL for u in W_): _e=pickle.load(open('F:/Lopside/ztf/el_big.pkl','rb')); EL.update({u:_e[u] for u in W_ if u not in EL and u in _e})
def one(u,SH):
    l=W_[u]; k=(inv[u],l['model']); S,H=SH[l['src']][:2]; sp=spin(S[k]); g=L_.shape(facets(H[k])); M=L_.frame(sp['lam'],sp['bet']); a=np.load(f'F:/Lopside/ztf/all/{u}.npy'); 
    if len(a)<30: return None
    a=a[np.argsort(a[:,0])]; _,i=np.unique(np.round(a[:,0],4),return_index=True); a=a[i]; jd,mag,sg,fid=a.T; jd=jd+15/86400; ea=earth(jd); s=kep(EL[u],jd); d=np.linalg.norm(s-ea,axis=1); s=kep(EL[u],jd-d*.0057755); e=s-ea; s,e=s@E2Q.T,e@E2Q.T; rs,rd=np.linalg.norm(s,axis=1),np.linalg.norm(e,axis=1); SS,OO=(-s/rs[:,None])@M,(-e/rd[:,None])@M; al=np.degrees(np.arccos(np.clip((SS*OO).sum(1),-1,1))); ang=L_.angle(sp,jd,rd); red=mag-5*np.log10(rs*rd); la,ls=np.degrees(np.arcsin(OO[:,2])),np.degrees(np.arcsin(SS[:,2])); sea=np.cumsum(np.r_[0,np.diff(jd)>90]); G=np.unique(np.c_[sea,fid],axis=0); D=np.c_[[((sea==x)&(fid==y)).astype(float) for x,y in G]].T; C=np.c_[D,al,np.exp(-al/1.5)]; W0=1/np.hypot(sg,.04)
    # table of brightness by angle for each group of close geometry
    key=(jd//4).astype(int); K,first,ki=np.unique(key,return_index=True,return_inverse=True); th=np.arange(72)*2*np.pi/72; c_,s_=np.cos(th),np.sin(th); lo=np.arctan2(OO[:,1],OO[:,0]); T=[]
    for f in first: t_=lambda v:np.ascontiguousarray(np.c_[c_*v[0]+s_*v[1],-s_*v[0]+c_*v[1],np.full(72,v[2])]); T.append(-2.5*np.log10(np.maximum(L_.light(*g,t_(SS[f]),t_(OO[f]),.1)[0],1e-9)))
    T=np.array(T); base=ang-(lo-lo[first][ki])
    def mod(da): x=((base+da)/(2*np.pi)*72)%72; j=x.astype(int); w=x-j; return T[ki,j%72]*(1-w)+T[ki,(j+1)%72]*w
    def run(da,it):
        y=red-mod(da); W=W0
        for _ in range(it): c=np.linalg.lstsq(C*W[:,None],y*W,rcond=None)[0]; r=y-C@c; W=W0/np.sqrt(1+(r/.1)**2)
        return np.sum(np.log1p((r/.1)**2)),r
    TT=jd-2457200; b=(9e9,0,0)
    for tot in np.linspace(-.12,.12,13):
        for d_ in np.linspace(-.12,.12,13):
            v=run(2*np.pi*(d_+tot*TT/TT[-1]),3)[0]
            if v<b[0]: b=(v,d_,tot)
    da=2*np.pi*(b[1]+b[2]*TT/TT[-1]); r=run(da,12)[1]; v,ar=g[2],g[0]; J=(ar[:,None,None]*v[:,:2,None]*v[:,None,:2]).sum(0); w,V=np.linalg.eigh(J); ax=np.arctan2(V[1,1],V[0,1]); f=lambda X:((np.arctan2(X[:,1],X[:,0])-(ang+da)-ax)/np.pi+.5)%1-.5
    qe,qs=np.degrees(f(OO)*np.pi),np.degrees(f(SS)*np.pi); inl=((abs(qe)<12)&(abs(la)<8))|((abs(qs)<12)&(abs(ls)<8)); off=np.isin(sea,np.unique(sea[inl]))&(abs(qe)>30)&(abs(qs)>30); sc=1.4826*np.median(abs(r-np.median(r)))
    if inl.sum()<3 or off.sum()<5: return (u,len(jd),int(inl.sum()),0,np.nan,np.nan,np.nan,sc,sp['P'],np.nan)
    m=r[inl].mean(); er=max(r[off].std(),sc)/np.sqrt(inl.sum()); return (u,len(jd),int(inl.sum()),len(np.unique(np.floor(jd[inl]))),m,m/er,r[off].mean(),sc,sp['P'],np.median(r[inl]),np.sqrt(w[0]/w[1]))
if __name__=='__main__':
    SH={s:pickle.load(open(f'F:/Lopside/{s}.pkl','rb')) for s in {l['src'] for l in W_.values()}}; U=ONLY or sorted(int(os.path.basename(f)[:-4]) for f in glob.glob('F:/Lopside/ztf/all/*.npy'))[PART::OF]; o=f'F:/Lopside/ztf/zs_{PART}.pkl'; done=pickle.load(open(o,'rb')) if os.path.exists(o) and not ONLY else {}; t0=time.time()
    for u in U:
        if u in done or time.time()-t0>(200 if ONLY else 540): continue
        try: done[u]=one(u,SH)
        except Exception as x: done[u]=None; print('ERR',u,repr(x)[:120])
        if ONLY: print(done[u],'%.1f s'%(time.time()-t0),flush=True)
    if not ONLY: pickle.dump(done,open(o,'wb')); print(len(done),'done %.0f s'%(time.time()-t0))
