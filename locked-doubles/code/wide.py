"""wide.py PART OF: rule C for every model of every asteroid -> wide/PART.pkl"""
import sys; sys.path.insert(0,'F:/Lopside'); from lc import *; import pickle,glob,time,os; from numpy.linalg import eigh; import parts; from build import spin,facets,dia,A; from step1 import phot; from step2 import prep,fit
part,of=int(sys.argv[1]),int(sys.argv[2]); os.makedirs('F:/Lopside/wide',exist_ok=True); M={}
for src in('raw1001','raw1101','raw1','raw'):
    S,H,T=pickle.load(open(f'F:/Lopside/{src}.pkl','rb'))
    for (a,m),s in S.items():
        if a in A and (a,m) in H and len(s.split())>5 and A[a]%of==part: M.setdefault(A[a],{})[m]=(s,H[(a,m)],src)
    del S,H,T
R=np.concatenate([np.load(f) for f in sorted(glob.glob('F:/Lopside/rows/*.npy'))]); n=R[:,0].astype(int); k=n%of==part; R,n=R[k],n[k]; o=np.argsort(n,kind='stable'); R,n=R[o],n[o]; U,i0=np.unique(n,return_index=True); i1=np.r_[i0[1:],len(n)]; L=[]; t0=time.time(); nb=0
for u,p,q_ in zip(U,i0,i1):
    r=R[p:q_]; _,ix=np.unique(np.round(r[:,1],4),return_index=True); r=r[ix]; D=dia(u)
    if D<10 or len(r)<30 or u not in M: continue
    seen=[]
    for mid,(s,h,src) in M[u].items():
        try:
            sp=spin(s); key=(round(sp['lam']),round(sp['bet']),round(sp['P'],3))
            if key in seen or not sp['P']>0: continue
            seen.append(key); g=shape(facets(h)); Mx=frame(sp['lam'],sp['bet']); a=angle(sp,r[:,1],r[:,24]); I=np.array([light(*g,turn(Mx,a+2*np.pi*j/24,r[:,18:21]),turn(Mx,a+2*np.pi*j/24,r[:,21:24]),.1)[0] for j in range(24)])
        except Exception as e: continue
        ph=phot(dict(r=r),dict(I=I))
        if ph is None or not(np.argmin(ph) in(0,1,23) and np.median(ph)/ph[0]>1.2): continue
        q3=facets(h); v,f,ax=parts.ell(q3); g=shape((v,f)); E=np.array([np.einsum('ni,ni->n',back(Mx,a+2*np.pi*j/24,light(*g,turn(Mx,a+2*np.pi*j/24,r[:,18:21]),turn(Mx,a+2*np.pi*j/24,r[:,21:24]),.1)[1]),r[:,15:18]) for j in range(24)]); m=dict(ell=E,B=np.stack([back(Mx,a,np.tile(e,(len(r),1))) for e in np.eye(3)],2)); d=dict(r=r,D=D); V,cm,C=parts.moments(q3); l,Ev=eigh(C); la=np.degrees(np.arctan2(Ev[1,2],Ev[0,2])); q=prep(d,m); c,x,y,cov=fit(*q[:5]); rec=dict(u=int(u),D=D,model=mid,src=src,P=sp['P'],lam=sp['lam'],bet=sp['bet'],n=len(r),c2=c[0],mx=c[1:].max(),x=x[0],y=y[0],cov=cov,la=la,ang=abs((np.degrees(np.arctan2(y[0],x[0]))-la+90)%180-90),ax=ax,ph=ph,scale=q[5],better=None)
        w=q[1]*q[5]; rec['chi0']=float(((q[2]*q[5])**2).sum()); rec['f']=q[5]
        if c[0]>c[1:].max():
            T=r[:,1].max()-r[:,1].min(); f0=24/sp['P']; fr=np.arange(24/400,24/3,.2/T); fr=fr[abs(fr-f0)>1/T]; cc=np.concatenate([fit(*q[:5],off=(z-f0)*T)[0] for z in np.array_split(fr,60)]); rec['better']=int((cc>c[0]).sum()); rec['blind']=float(cc.max()); rec['tried']=int(8*T-24/400*T); nb+=1
        L.append(rec)
pickle.dump(L,open(f'F:/Lopside/wide/{part}.pkl','wb')); print('DONE models',len(L),'blind',nb,'%.0f s'%(time.time()-t0))
