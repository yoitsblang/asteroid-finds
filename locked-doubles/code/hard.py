"""hostile checks H1, H2, H4, H5, H6 for the asteroids given"""
import sys; sys.path.insert(0,'F:/Lopside'); from lc import *; import pickle,csv,glob,time,os; from numpy.linalg import eigh
import parts,step2; from build import spin,facets,dia,A; from step1 import phot; from step2 import fit
def prep(d,m,kell=.87,sh=.015,rob=True,add=None):
    r=d['r']; R=d['D']/2; mk=r[:,4]; em=m['ell'].mean(0); y=r[:,7]-kell*(m['ell'][0]-em)*R*mk; y=y if add is None else y+add; s=np.sqrt(r[:,2]+r[:,3]+.2**2+(sh*d['D']*mk)**2); C=np.c_[r[:,8:14],np.ones(len(y)),em*R*mk]; B=np.einsum('nij,ni->nj',m['B'],r[:,15:18])*(R*mk)[:,None]; t=r[:,1]; w=1/s; C=C/np.sqrt((C**2).sum(0))
    for _ in range(6 if rob else 1):
        Q=np.linalg.qr(C*w[:,None])[0]; e=y*w-Q@(Q.T@(y*w)); q=1.4826*np.median(abs(e))
        if rob: w=1/s/np.sqrt(1+(e/3/max(q,.3))**2)
    f=max(.5,np.sqrt((e**2).sum()/max(5,len(y)-8))); return Q,w/f,e/f,B,t,f
want=set(map(int,sys.argv[1:])); M={}
for src in('raw1001','raw1101','raw1','raw'):
    if not os.path.exists(f'F:/Lopside/{src}.pkl'): continue
    S,H,T=pickle.load(open(f'F:/Lopside/{src}.pkl','rb'))
    for (a,k),s in S.items():
        if A.get(a) in want and (a,k) in H and len(s.split())>5: M.setdefault(A[a],{})[k]=(s,H[(a,k)],src)
    del S,H,T
R=np.concatenate([np.load(f) for f in sorted(glob.glob('F:/Lopside/rows/*.npy'))]); rng=np.random.default_rng(3); out={}
for u in sorted(want):
    r=R[R[:,0].astype(int)==u]; _,ix=np.unique(np.round(r[:,1],4),return_index=True); r=r[ix]; D=dia(u); d=dict(r=r,D=D); print('\n%d D %.0f n %d'%(u,D,len(r)))
    for mid,(s,h,src) in M[u].items():
        sp=spin(s); g=shape(facets(h)); Mx=frame(sp['lam'],sp['bet']); a=angle(sp,r[:,1],r[:,24]); I=np.array([light(*g,turn(Mx,a+2*np.pi*j/24,r[:,18:21]),turn(Mx,a+2*np.pi*j/24,r[:,21:24]),.1)[0] for j in range(24)]); ph=phot(dict(r=r),dict(I=I)); q3=facets(h); v,f_,ax=parts.ell(q3); g2=shape((v,f_)); E=np.zeros((24,len(r)))
        for j in range(24): b=a+2*np.pi*j/24; E[j]=np.einsum('ni,ni->n',back(Mx,b,light(*g2,turn(Mx,b,r[:,18:21]),turn(Mx,b,r[:,21:24]),.1)[1]),r[:,15:18])
        m=dict(ell=E,B=np.stack([back(Mx,a,np.tile(e,(len(r),1))) for e in np.eye(3)],2)); V,cm,C=parts.moments(q3); l,Ev=eigh(C); la=np.degrees(np.arctan2(Ev[1,2],Ev[0,2]))
        def one(**k): q=prep(d,m,**k); c,x,y,cov=fit(*q[:5]); return c,x[0],y[0],q
        def txt(c,x,y): return 'chi2 %.1f (best false %.1f) off %.1f%% axis %.0f'%(c[0],c[1:].max(),100*np.hypot(x,y),abs((np.degrees(np.arctan2(y,x))-la+90)%180-90))
        c,x,y,q=one(); print(' model %d %s P %.4f pole %.0f %.0f bright %.3f/%.3f best turn %d: %s'%(mid,src,sp['P'],sp['lam'],sp['bet'],ph[0],np.median(ph),ph.argmin(),txt(c,x,y)))
        for nm,k in(('no shape noise',dict(sh=0)),('3% shape noise',dict(sh=.03)),('not robust',dict(rob=False)),('no ellipsoid',dict(kell=0))): print('    %-15s %s'%(nm,txt(*one(**k)[:3])))
        Q,w,e,B,t,f=q; T=0; mx=[]
        for _ in range(500): e2=e[rng.permutation(len(e))]; e2=e2-Q@(Q.T@e2); mx.append(fit(Q,w,e2,B,t,off=np.zeros(1))[0][0])
        mx=np.array(mx); print('    shuffled residuals 500x: highest %.1f, as good as true: %d'%(mx.max(),(mx>=c[0]).sum()))
        bk=[]
        for th in np.radians([0,60,120,180,240,300]): am=.10; add=B[:,0]*am*np.cos(th)+B[:,1]*am*np.sin(th); c2,x2,y2,_=one(add=add); bk.append((100*np.hypot(x2-x,y2-y),np.degrees((np.arctan2(y2-y,x2-x)-th+np.pi)%(2*np.pi)-np.pi)))
        print('    planted 10%% on top, came back: %s'%' '.join('%.1f%%/%+.0f'%z for z in bk))
