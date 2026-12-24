"""TEST Z: ZTF alert brightness against the two-body model as fitted to TESS"""
import sys; u=int(sys.argv[1]); f=sys.argv[2]; LAT=float(sys.argv[3]) if len(sys.argv)>3 else 15; sys.argv=['x','none']; exec(open('F:/Lopside/tess/two.py',encoding='utf8').read().split("if __name__")[0])
z=pickle.load(open(f'F:/Lopside/tess/two_{f}.pkl','rb')); k,a,el,sh,tl=z['best'][0][1:]; l=B[u]; S=pickle.load(open(f'F:/Lopside/{l["src"]}.pkl','rb')); aid=[q for q,n in A.items() if n==u][0]; sp=spin(S[0][(aid,l['model'])]); g=L_.shape(facets(S[1][(aid,l['model'])])); del S; M=L_.frame(sp['lam'],sp['bet'])
R=json.load(open(f'F:/Lopside/ztf/fink_{u}.json')); jd=np.array([r['i:jd'] for r in R])+15/86400; mag=np.array([r['i:magpsf'] for r in R]); sg=np.array([r['i:sigmapsf'] for r in R]); fid=np.array([r['i:fid'] for r in R]); o=np.argsort(jd); jd,mag,sg,fid=jd[o],mag[o],sg[o],fid[o]; _,i=np.unique(np.round(jd,4),return_index=True); jd,mag,sg,fid=jd[i],mag[i],sg[i],fid[i]
j0,j1=jd.min()-3,jd.max()+3; hs=vec(u,'500@10',j0,j1); he=vec(u,'500@399',j0,j1); AU=149597870.7; I=lambda v:np.c_[[np.interp(jd,v[:,0],v[:,1+k_]) for k_ in range(3)]].T/AU
s,e=I(hs),I(he); rs,re_=np.linalg.norm(s,axis=1),np.linalg.norm(e,axis=1); SS,OO=(-s/rs[:,None])@M,(-e/re_[:,None])@M; al=np.degrees(np.arccos(np.clip((SS*OO).sum(1),-1,1))); ang=L_.angle(sp,jd,re_); red=mag-5*np.log10(rs*re_); la=np.degrees(np.arcsin(OO[:,2])); ls=np.degrees(np.arcsin(SS[:,2]))
sea=np.cumsum(np.r_[0,np.diff(jd)>90]); near=abs(la)<LAT
def tilt(v): b=np.arcsin(v[:,2])+np.radians(tl); lo=np.arctan2(v[:,1],v[:,0]); return np.c_[np.cos(b)*np.cos(lo),np.cos(b)*np.sin(lo),np.sin(b)]
St,Ot=tilt(SS),tilt(OO)
def pair(an,av,ix,N=22): return np.array([lc2(np.array([an[i]-sh]),St[i],Ot[i],k,av,el,N,False)[0][0] for i in ix])
ix=np.where(near)[0]; print(u,'ZTF nights',len(np.unique(np.floor(jd))),'points',len(jd),'| with Earth within',LAT,'deg of the equator:',len(ix)); 
for q in np.unique(sea[ix]): w=ix[sea[ix]==q]; print('   season',int(q),'JD %.0f to %.0f'%(jd[w].min(),jd[w].max()),len(w),'points, latitude %.0f to %.0f'%(la[w].min(),la[w].max()),'sun %.0f to %.0f'%(ls[w].min(),ls[w].max()))
G=np.arange(360)/360*2*np.pi
def table(i): return lc2(G,St[i],Ot[i],k,a,el,22,False)[0],lc2(G,St[i],Ot[i],k,1e4,el,22,False)[0]
T={}      # one table per 3 days (geometry changes slowly); angle an is measured from the direction of the observer in the fixed frame
def bright(da):
    m,m0=np.empty(len(ix)),np.empty(len(ix))
    for n,i in enumerate(ix):
        key=int(jd[i]//3)
        if key not in T: T[key]=(i,*table(i))
        r,t1,t0=T[key]; lo=np.arctan2(Ot[i,1],Ot[i,0])-np.arctan2(Ot[r,1],Ot[r,0]); x=(ang[i]-sh-lo+da)%(2*np.pi); m[n]=np.interp(x,G,t1,period=2*np.pi); m0[n]=np.interp(x,G,t0,period=2*np.pi)
    return -2.5*np.log10(m/m0),-2.5*np.log10(m0)
grp=np.unique(np.c_[sea[ix],fid[ix]],axis=0); D=np.c_[[((sea[ix]==q)&(fid[ix]==w)).astype(float) for q,w in grp]].T; D=D[:,D.sum(0)>2]; use=D.sum(1)>0
def fit(da,full=False):
    E,U=bright(da); y=(red[ix]-U)[use]; C=np.c_[D[use],al[ix][use],E[use]]; W=1/np.hypot(sg[ix][use],.05)
    for _ in range(15): x=np.linalg.lstsq(C*W[:,None],y*W,rcond=None)[0]; r=y-C@x; sc=max(1.4826*np.median(abs(r)),.02); W=1/np.hypot(sg[ix][use],.05)/np.sqrt(1+(r/3/sc)**2)
    Q=np.linalg.pinv((C*W[:,None]).T@(C*W[:,None])); er=np.sqrt(Q[-1,-1]*max(1,np.sum((r*W)**2)/max(len(y)-C.shape[1],1))); cost=np.sum(np.log1p((r/.1/3)**2)); return (x[-1],er,cost,sc,E[use],r+x[-1]*E[use],r) if full else (x[-1],er,cost)
sh_=np.radians(360*np.linspace(-.03,.03,7)); bst=lambda c: min((fit(c+d_) for d_ in sh_),key=lambda v:v[2])
if __name__=='__main__' and len(ix)>8:
    b=[(fit(d_)+(d_/2/np.pi,)) for d_ in sh_]; j=int(np.argmin([v[2] for v in b])); s0=fit(sh_[j],True); print('  shift %+.3f turns | strength %.2f +- %.2f | scatter %.3f mag | points in a predicted loss over 0.1 mag: %d'%(b[j][3],s0[0],s0[1],s0[3],(s0[4]>.1).sum())); print('  with shift 0: %.2f +- %.2f'%fit(0.)[:2])
    rng=np.random.default_rng(3); F=[]
    for _ in range(200):
        h=rng.uniform(.06,.44)*2*np.pi*rng.choice([1,1]); h+=np.pi*rng.integers(2); F.append(bst(h))
    F=np.array(F); print('  false turns: cost better than the true one %d of 200; strength/error median %.1f, 95 %% %.1f, true %.1f'%((F[:,2]<b[j][2]).sum(),np.median(F[:,0]/F[:,1]),np.percentile(F[:,0]/F[:,1],95),s0[0]/s0[1]))
    pickle.dump(dict(E=s0[4],r=s0[5],jd=jd[ix][use],q=((ang[ix]-sh-np.arctan2(Ot[ix,1],Ot[ix,0]))/2/np.pi%1)[use],sg=sg[ix][use],res=s0[6],F=F),open(f'F:/Lopside/ztf/z_{u}.pkl','wb'))
