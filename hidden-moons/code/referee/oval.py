"""own oval orbit for 2786 from Gaia rows: which e and orientation does Gaia allow, and what time split between the two passages does that give?"""
from ref import *
from geo2 import geom
import time
t0=time.time(); r=load([2786])[2786]; d={x['n']:x for x in json.load(open('F:/Moons/ps1_cv.json'))}[2786]; D,U,y,V,t=prep(r,'his'); lt=1/(r[:,4]*np.pi/180/3.6e6*1.495978707e8)*.0057755183; tm=(r[:,1]-lt); t=tm-tm.mean(); T=np.ptp(t); c0=y@y
jd=2459600+np.arange(9,36,.05); A,E=geom(2786,jd); De=A-E; LS=De/np.linalg.norm(De,axis=1)[:,None]; l2=np.linalg.norm(De,axis=1)*.0057755183
def kE(M,e):
    E=M+e*np.sin(M)
    for _ in range(12): E=E-(E-e*np.sin(E)-M)/(1-e*np.cos(E))
    return E
def fit(f,n,e,M0,full=False):
    a,b=frame(n); E=kE(M0+2*np.pi*f*t,e); X,Y=np.cos(E)-e,np.sqrt(1-e*e)*np.sin(E); C=np.c_[(V@a)*X+(V@b)*Y,(V@b)*X-(V@a)*Y]; C=C-U@(U.T@C); G=C.T@C; g=C.T@y; z=np.linalg.solve(G,g); c=c0-g@z
    return (c,z,a,b) if full else c
def conj(f,n,e,M0,z,a,b):
    tt=jd-l2-tm.mean(); E=kE(M0+2*np.pi*f*tt,e); X,Y=np.cos(E)-e,np.sqrt(1-e*e)*np.sin(E); th=np.unwrap(np.arctan2(z[0]*Y+z[1]*X,z[0]*X-z[1]*Y)); lon=np.unwrap(np.arctan2(LS@b,LS@a)); o=[]
    for add in (0,np.pi): q=(th-lon-add)/2/np.pi; k=np.arange(np.ceil(q[0]),np.floor(q[-1])+1); o.append(np.interp(k,q,jd)-2459000)
    s=((o[1][0]-o[0][0])/6.3283)%1; return o,s
rng=np.random.default_rng(2); f0=1/d['P']; n0=np.array(d['pole']); n0/=np.linalg.norm(n0); res=[]
for e in np.r_[0,np.arange(.1,.66,.05)]:
    for M0 in (np.arange(0,2*np.pi,2*np.pi/20) if e>0 else [0.]):
        b=(1e9,)
        if e==0 or True:
            f,n=f0,n0; c=fit(f,n,e,M0); sf,sn=.1/T,.12
            for it in range(4):
                for _ in range(28):
                    f2=f+rng.normal()*sf; n2=n+rng.normal(size=3)*sn; n2/=np.linalg.norm(n2); c2=fit(f2,n2,e,M0)
                    if c2<c: c,f,n=c2,f2,n2
                sf*=.5; sn*=.5
        cc,z,a,bb=fit(f,n,e,M0,True); o,s=conj(f,n,e,M0,z,a,bb); lat=np.degrees(np.arcsin(LS[len(LS)//2]@n)); res.append((e,M0,c,s,lat,o))
    if time.time()-t0>90: print('stopped at e',e); break
N=len(y); print('N %d, circle chi2 %.1f, best oval %.1f at e %.2f'%(N,res[0][2],min(x[2] for x in res),min(res,key=lambda x:x[2])[0])); 
for e in sorted({x[0] for x in res}): q=[x for x in res if x[0]==e]; b=min(q,key=lambda x:x[2]); w=[x for x in q if abs(min(x[3],1-x[3])-.298)<.03]; bw=min(w,key=lambda x:x[2]) if w else None; print('e %.2f best chi2 %.1f, split %.2f, lat %.0f | with the split 0.30+-0.03: %s'%(e,b[2],b[3],b[4],'chi2 %.1f lat %.0f passages %s / %s'%(bw[2],bw[4],np.round(bw[5][0][:3],2),np.round(bw[5][1][:3],2)) if bw else '-'))
print('%.0f s'%(time.time()-t0))
