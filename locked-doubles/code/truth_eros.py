import sys; sys.path.insert(0,'F:/Lopside'); from lc import *; import glob,csv
from step2 import fit
@nb.njit(cache=True,parallel=False,fastmath=True)
def lightsh(ar,nr,ce,V0,E1,E2,S,O,c):
    N=len(S); F=len(ar); I=np.zeros(N); X=np.zeros((N,3))
    for i in range(N):
        for k in range(F):
            m0=nr[k]@S[i]; m=nr[k]@O[i]
            if m0<=0 or m<=0: continue
            bad=False
            for d in (S[i],O[i]):
                for q in range(F):
                    if q==k: continue
                    px=d[1]*E2[q,2]-d[2]*E2[q,1]; py=d[2]*E2[q,0]-d[0]*E2[q,2]; pz=d[0]*E2[q,1]-d[1]*E2[q,0]; det=E1[q,0]*px+E1[q,1]*py+E1[q,2]*pz
                    if abs(det)<1e-12: continue
                    tx=ce[k,0]+1e-4*nr[k,0]-V0[q,0]; ty=ce[k,1]+1e-4*nr[k,1]-V0[q,1]; tz=ce[k,2]+1e-4*nr[k,2]-V0[q,2]; u=(tx*px+ty*py+tz*pz)/det
                    if u<0 or u>1: continue
                    qx=ty*E1[q,2]-tz*E1[q,1]; qy=tz*E1[q,0]-tx*E1[q,2]; qz=tx*E1[q,1]-ty*E1[q,0]; v=(d[0]*qx+d[1]*qy+d[2]*qz)/det
                    if v<0 or u+v>1: continue
                    if (E2[q,0]*qx+E2[q,1]*qy+E2[q,2]*qz)/det>1e-6: bad=True; break
                if bad: break
            if bad: continue
            w=ar[k]*m*m0*(c+1/(m+m0)); I[i]+=w; X[i]+=w*ce[k]
        if I[i]>0: X[i]/=I[i]
    return I,X
def load(f,step,west=False):
    A=np.loadtxt(f); D={(round(a,2),round(-b if west else b,2)%360):r for a,b,r in A}; la=np.arange(-90,90.1,step); lo=np.arange(0,360,step); v=[];ix={}
    for i,a in enumerate(la):
        for j,b in enumerate(lo): r=D.get((a,b),D.get((a,0.0))); ix[i,j]=len(v); v.append((r*np.cos(np.radians(a))*np.cos(np.radians(b)),r*np.cos(np.radians(a))*np.sin(np.radians(b)),r*np.sin(np.radians(a))))
    f=[]; n=len(lo)
    for i in range(len(la)-1):
        for j in range(n):
            a,b,c,d=ix[i,j],ix[i,(j+1)%n],ix[i+1,j],ix[i+1,(j+1)%n]
            if i>0: f.append((a,b,d))
            if i<len(la)-2: f.append((a,d,c))
    return np.array(v),np.array(f)

def grid(fn,step):
    L=open(fn).read().split('\n'); nv,nf=map(int,L[0].split()[:2]); V=np.array([[float(x) for x in l.split()[1:4]] for l in L[1:nv+1]]); F=np.array([[int(x)-1 for x in l.split()[1:4]] for l in L[nv+1:nv+1+nf]])
    la=np.arange(-90,90.1,step); lo=np.arange(0,360,step); a,b,c=V[F[:,0]],V[F[:,1]],V[F[:,2]]; e1,e2=b-a,c-a; n=np.cross(e1,e2); v=[]; ix={}
    for i,p in enumerate(la):
        for j,q in enumerate(lo):
            if abs(p)>89 and j>0: ix[i,j]=ix[i,0]; continue
            d=np.array([np.cos(np.radians(p))*np.cos(np.radians(q)),np.cos(np.radians(p))*np.sin(np.radians(q)),np.sin(np.radians(p))]); h=np.cross(d,e2); det=(e1*h).sum(1); T=-a; uu=(T*h).sum(1)/det; Q=np.cross(T,e1); vv=(Q@d)/det; tt=(e2*Q).sum(1)/det; ok=(uu>=-1e-9)&(vv>=-1e-9)&(uu+vv<=1+1e-9)&(tt>0); ix[i,j]=len(v); v.append(d*tt[ok].max())
    f=[]; m=len(lo)
    for i in range(len(la)-1):
        for j in range(m):
            A,B,C,D=ix[i,j],ix[i,(j+1)%m],ix[i+1,j],ix[i+1,(j+1)%m]
            if i>0: f.append((A,B,D))
            if i<len(la)-2: f.append((A,D,C))
    return np.array(v),np.array(f)
R=np.concatenate([np.load(f) for f in sorted(glob.glob('F:/Lopside/rows/*.npy'))])
for nm,u,ra,de,W0,Wd in(('eros',433,11.363,17.232,326.08,1639.38928),):
    v,f=grid('F:/Lopside/lit/real/eros.tab',10); a,b,c=v[f[:,0]],v[f[:,1]],v[f[:,2]]; vol=(a*np.cross(b,c)).sum(1)/6; V=vol.sum(); cm=((a+b+c)/4*vol[:,None]).sum(0)/V; Req=(3*V/4/np.pi)**(1/3); print(nm,'volume radius %.2f km, volume sign %+.0f, centre of volume %s km, facets %d'%(Req,np.sign(V),np.round(cm,2),len(f)))
    a,b,c=a-cm,b-cm,c-cm; cr=np.cross(b-a,c-a)/2; ar=np.linalg.norm(cr,axis=1); nr=cr/ar[:,None]; ce=(a+b+c)/3
    r=R[R[:,0].astype(int)==u]; _,ix=np.unique(np.round(r[:,1],4),return_index=True); r=r[ix]; ra,de=np.radians(ra),np.radians(de); z=np.array([np.cos(de)*np.cos(ra),np.cos(de)*np.sin(ra),np.sin(de)]); Q=np.array([-np.sin(ra),np.cos(ra),0]); M=np.stack([Q,np.cross(z,Q),z],1); t=r[:,1]-r[:,24]/CL; w=np.radians(W0+Wd*(t-2451545.0)); K=24; X=np.zeros((K,len(r))); In=np.zeros((K,len(r))); body=None
    for j in range(K):
        q=w+2*np.pi*j/K; I,x=lightsh(ar,nr,ce,a,b-a,c-a,turn(M,q,r[:,18:21]),turn(M,q,r[:,21:24]),.1); In[j]=I; X[j]=np.einsum('ni,ni->n',back(M,q,x),r[:,15:18])
        if j==0: print('  mean light centre in the body, km:',np.round(x.mean(0),2),'= %.1f %% of the radius in the equator plane'%(100*np.hypot(*x.mean(0)[:2])/Req)); body=x.mean(0)
    g=r[:,14]-5*np.log10(r[:,24]*r[:,25]); ok=np.isfinite(g); ph=[]
    for j in range(K): B=np.c_[np.ones(ok.sum()),r[ok,5]]; y=g[ok]+2.5*np.log10(In[j][ok]); e=y-B@np.linalg.lstsq(B,y,rcond=None)[0]; ph.append(1.4826*np.median(abs(e)))
    print('  brightness: scatter at the true meridian %.3f mag, best turn %d x 15 deg (%.3f), median %.3f'%(ph[0],int(np.argmin(ph)),min(ph),np.median(ph)))
    mk=r[:,4]; y=r[:,7]; s=np.sqrt(r[:,2]+r[:,3]+.2**2+(.015*2*Req*mk)**2); mean=X.mean(0)
    def go(cols,W):
        C=np.c_[r[:,8:14],np.ones(len(y)),mean*mk]; C=C/np.sqrt((C**2).sum(0)); w_=1/s
        for _ in range(6): QQ=np.linalg.qr(C*w_[:,None])[0]; e=y*w_-QQ@(QQ.T@(y*w_)); qq=1.4826*np.median(abs(e)); w_=1/s/np.sqrt(1+(e/3/max(qq,.3))**2)
        ff=max(.5,np.sqrt((e**2).sum()/max(5,len(y)-8))); e=e/ff; w_=w_/ff; p=W*mk*w_; p=p-QQ@(QQ.T@p); return (p*e).sum()/(p*p).sum(),1/np.sqrt((p*p).sum()),(p*e).sum()**2/(p*p).sum(),ff
    k=[go(0,X[j]-mean) for j in range(K)]; print('  passages %d, swing k at the true meridian %.2f +- %.2f (chi2 %.1f), error scale %.2f'%(len(r),k[0][0],k[0][1],k[0][2],k[0][3])); print('  brightness scatter by turned meridian:',np.round(ph,3)); print('  k by turned meridian (15 deg steps):',np.round([z[0] for z in k],2)); import json; json.dump(dict(name=nm,n=len(r),k=[float(z[0]) for z in k],err=[float(z[1]) for z in k],chi2=[float(z[2]) for z in k],bright=[float(z) for z in ph],Req=float(Req)),open(f'F:/Lopside/truth_{u}.json','w'))
