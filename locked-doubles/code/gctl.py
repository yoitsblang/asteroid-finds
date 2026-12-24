import sys; sys.path.insert(0,'F:/Lopside'); from lc import *; import pickle,glob; from build import spin,facets,A
part,of=int(sys.argv[1]),int(sys.argv[2]); L=[]
for f in sorted(glob.glob('F:/Lopside/wide/*.pkl')): L+=pickle.load(open(f,'rb'))
C={}
for l in L: C.setdefault(l['u'],[]).append(l)
B={}
for u,v in C.items():
    if max(l['c2'] for l in v)<6 and 12<=v[0]['P']<=140 and v[0]['ax'][0]/v[0]['ax'][1]>1.15: B[u]=min(v,key=lambda l:l['ph'][0])
US=sorted(B)[part::of]; R=np.concatenate([np.load(f) for f in sorted(glob.glob('F:/Lopside/rows/*.npy'))]); n=R[:,0].astype(int); inv={v:k for k,v in A.items()}; P={s:pickle.load(open(f'F:/Lopside/{s}.pkl','rb')) for s in {B[u]['src'] for u in US}}
out=[]
for u in US:
    l=B[u]; S,H,_=P[l['src']]; k=(inv[u],l['model']); sp=spin(S[k]); g=shape(facets(H[k])); M=frame(sp['lam'],sp['bet']); r=R[n==u]; _,ix=np.unique(np.round(r[:,1],4),return_index=True); r=r[ix]; a=angle(sp,r[:,1],r[:,24]); I=light(*g,turn(M,a,r[:,18:21]),turn(M,a,r[:,21:24]),.1)[0]; m=r[:,14]-5*np.log10(r[:,24]*r[:,25]); ok=np.isfinite(m); o=r[:,21:24]@M; s=r[:,18:21]@M; lat=np.degrees(np.arcsin(o[:,2])); ls=np.degrees(np.arcsin(s[:,2])); B_=np.c_[np.ones(len(r)),r[:,5]]; y=m+2.5*np.log10(I); w=ok.astype(float)
    for _ in range(8): x=np.linalg.lstsq(B_[ok]*w[ok,None],y[ok]*w[ok],rcond=None)[0]; e=y-B_@x; q=1.4826*np.nanmedian(abs(e)); w=1/np.sqrt(1+(np.nan_to_num(e)/2/q)**2)*ok
    # model's own minima: use turn seen from the middle of Earth and Sun, relative to the long axis
    d=o+s; f=((np.arctan2(d[:,1],d[:,0])-a+a-np.radians(l['la']))/np.pi) if False else None
    b=turn(M,a,r[:,21:24])+turn(M,a,r[:,18:21]); th=(np.degrees(np.arctan2(b[:,1],b[:,0]))-l['la']+90)%180-90; near=ok&(abs(th)<14.4)&(abs(lat+ls)/2<12); far=ok&~near
    for nm,z0 in (('in line',0),('quarter turn',90)):
        t2=(th-z0+90)%180-90; k=ok&(abs(t2)<14.4)&(abs(lat+ls)/2<12); out.append((u,nm,int(k.sum()),int((k&(e>5*q)&(e>.10)).sum()),int((k&(e<-5*q)&(e<-.10)).sum()),float(np.nanmax(np.where(k,e,-9))),q,sp['P'],l['c2']))
pickle.dump(out,open(f'F:/Lopside/gctl_{part}.pkl','wb')); print('done',len(US))
