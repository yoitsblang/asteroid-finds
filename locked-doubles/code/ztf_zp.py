"""one-body model with its spin period and start angle set free on the ZTF points; then who is still too faint"""
import sys; u=int(sys.argv[1]); sys.argv=['x','none']; exec(open('F:/Lopside/tess/two.py',encoding='utf8').read().split("if __name__")[0]); AU=149597870.7
l=B[u]; S=pickle.load(open(f'F:/Lopside/{l["src"]}.pkl','rb')); aid=[q for q,n in A.items() if n==u][0]; sp=spin(S[0][(aid,l['model'])]); g=L_.shape(facets(S[1][(aid,l['model'])])); del S; M=L_.frame(sp['lam'],sp['bet'])
R=json.load(open(f'F:/Lopside/ztf/fink_{u}.json')); jd,mag,sg,fid=(np.array([r[c] for r in R],float) for c in('i:jd','i:magpsf','i:sigmapsf','i:fid')); jd+=15/86400; _,i=np.unique(np.round(jd,4),return_index=True); jd,mag,sg,fid=jd[i],mag[i],sg[i],fid[i]
j0,j1=jd.min()-3,jd.max()+3; hs=vec(u,'500@10',j0,j1); he=vec(u,'500@399',j0,j1); I=lambda v:np.c_[[np.interp(jd,v[:,0],v[:,1+k_]) for k_ in range(3)]].T/AU; s,e=I(hs),I(he); rs,re_=np.linalg.norm(s,axis=1),np.linalg.norm(e,axis=1); SS,OO=(-s/rs[:,None])@M,(-e/re_[:,None])@M; al=np.degrees(np.arccos(np.clip((SS*OO).sum(1),-1,1))); ang=L_.angle(sp,jd,re_); red=mag-5*np.log10(rs*re_); la,ls=np.degrees(np.arcsin(OO[:,2])),np.degrees(np.arcsin(SS[:,2])); sea=np.cumsum(np.r_[0,np.diff(jd)>90]); G=np.unique(np.c_[sea,fid],axis=0); D=np.c_[[((sea==a)&(fid==b)).astype(float) for a,b in G]].T; C=np.c_[D,al,np.exp(-al/1.5)]; T0=2457200.; P=sp['P']/24
def run(dphi,dn):
    a_=ang+dphi+2*np.pi*dn*(jd-T0); c_,s_=np.cos(a_),np.sin(a_); t_=lambda v:np.ascontiguousarray(np.c_[c_*v[:,0]+s_*v[:,1],-s_*v[:,0]+c_*v[:,1],v[:,2]]); E_=t_(OO); m=-2.5*np.log10(L_.light(*g,t_(SS),E_,.1)[0]); y=red-m; W=1/np.hypot(sg,.04)
    for _ in range(8): c=np.linalg.lstsq(C*W[:,None],y*W,rcond=None)[0]; r=y-C@c; W=1/np.hypot(sg,.04)/np.sqrt(1+(r/.12)**2)
    return np.sum(np.log1p((r/.12)**2)),r,E_
Tb=(jd.max()-T0); best=(9e9,0,0)
for tot in np.linspace(-.12,.12,25):      # turns gained by the last point
    for d_ in np.linspace(-.12,.12,13)*2*np.pi:
        v=run(d_,tot/Tb)[0]
        if v<best[0]: best=(v,d_,tot/Tb)
v0=run(0,0)[0]; r,E_=run(*best[1:])[1:]; q=((np.arctan2(E_[:,1],E_[:,0])-np.arctan2(l['y'],l['x']))/np.pi+.5)%1-.5; sc=1.4826*np.median(abs(r)); print(u,'cost as published %.1f, free spin %.1f; angle %+.0f deg in 2015, %+.0f at the end; P %.5f -> %.5f h; scatter %.3f'%(v0,best[0],np.degrees(best[1]),np.degrees(best[1]+2*np.pi*best[2]*Tb),sp['P'],24/(1/P+best[2]),sc))
b=np.argsort(-r)[:14]; print('  faintest: (mag, JD, angle to line, Earth lat, Sun lat, phase angle)',[(round(float(r[k]),2),round(float(jd[k]),1),int(q[k]*180),int(la[k]),int(ls[k]),int(al[k])) for k in b]); print('  over 4 scatter: too faint %d, too bright %d of %d'%((r>4*sc).sum(),(r<-4*sc).sum(),len(r)))
np.savez(f'F:/Lopside/ztf/zp_{u}.npz',r=r,q=q,la=la,ls=ls,jd=jd,al=al,sg=sg,fid=fid,best=best)
