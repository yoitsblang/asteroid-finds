"""drift.py PART OF TAG: orbit of every asteroid from Gaia alone with a free push along its path (no prior). Prints sizes of errors only. out/TAG_NNN.pkl: per asteroid the 10 x 10 triangle of [state 6, along 7, radial 8, out of plane 9 | measured]"""
import sys,os,glob,pickle,time,numpy as np; sys.path[:0]=['F:/Yark','F:/Masses']; os.chdir('F:/Masses')
from yfit import *; os.chdir('F:/Yark'); K_=0.01720209895
JM=np.array([-1,-2])
def solve(H,y,cols):
    A=H[:,cols]; sc=np.sqrt((A**2).sum(0))+1e-300; U,S,Vt=np.linalg.svd(A/sc,full_matrices=False); x=(Vt.T@((U.T@y)/S))/sc; C=(Vt.T/S)@(Vt.T/S).T/sc/sc[:,None]; return x,C
def fit(n,H,g,D=None):
    z=Test(n,H,g)
    if D: z.D=D
    f=1.; ok=None
    for it in range(5):
        z.integrate(PGM0,JM); z.residuals(); s=z.s*f; w=np.ones(len(z.o),bool) if it<2 else ok
        x,C=solve(z.h[w]/s[w,None],z.o[w]/s[w],list(range(7))); e=(z.o-z.h[:,:7]@x)/z.s; m=np.median(abs(e))*1.4826 if it<2 else 1; ok=abs(e)<5*max(m,1.)
        if ok.sum()<12: raise ValueError('few')
        f=max(1.,np.sqrt((e[ok]**2).sum()/max(ok.sum()-7,1))); st=np.abs(x[:3]).max()*AU
        if it<3:
            if np.abs(x[:3]).max()>1e-3: raise ValueError('far')
            z.x+=x[:3]; z.v+=x[3:6]; z.A2+=x[6]
        elif st<2: break
        else: z.x+=x[:3]; z.v+=x[3:6]; z.A2+=x[6]
    s=z.s*f; x,C=solve(z.h[ok]/s[ok,None],z.o[ok]/s[ok],list(range(7))); R=np.linalg.qr(np.c_[z.h[ok]/s[ok,None],z.o[ok]/s[ok]],mode='r')
    P,V=pl(z.t0); r=z.x-P[0]; v=z.v-V[0]; a=1/(2/np.linalg.norm(r)-v@v/GMP[0]); nn=np.sqrt(GMP[0]/a**3); k=2/a**2/nn*365.25*1e6
    return dict(R=R,A2=z.A2,k=k,a=a,g=z.gm,D=z.D,f=f,n=int(ok.sum()),drop=int((~ok).sum()),T=(z.tt.min(),z.tt.max()),sv=np.sqrt(C[6,6])*k,x=z.x,v=z.v,t0=z.t0)
if __name__=='__main__':
    part,of,tag=int(sys.argv[1]),int(sys.argv[2]),sys.argv[3]; lim=float(sys.argv[4]) if len(sys.argv)>4 else 1e9; os.makedirs('out',exist_ok=True); t0=time.time()
    M=np.load('members.npy'); HM=dict(zip(M[:,0].astype(int).tolist(),M[:,5]))
    if tag=='h': HM.update({int(r[0]):r[1] for r in np.load('hlist.npy')})
    elif tag!='y': Zz=np.load('F:/Masses/enc.npz'); HM.update(dict(zip(Zz['tn'].tolist(),Zz['H']))); Sp=np.load('spin.npy'); [HM.setdefault(int(r[0]),r[8]-3.3) for r in Sp]; Zl=np.load('zlist.npy'); [HM.setdefault(int(r[0]),r[1]-3.3) for r in Zl]
    while time.time()-t0<lim:
        F=[f for f in sorted(glob.glob(f'gaia/{tag}[0-9][0-9][0-9].npy')) if int(f[-7:-4])%of==part and os.path.exists(f.replace('.npy','_t.npy')) and not os.path.exists('out/'+os.path.basename(f)[:-4]+'.pkl')]
        if not F:
            if os.path.exists(f'gaia_{tag}.done'): break
            time.sleep(20); continue
        f=F[0]; a=np.load(f); t=np.load(f.replace('.npy','_t.npy')); o=np.lexsort((a[:,1],a[:,0])); a,t=a[o],t[o]; u,s=np.unique(a[:,0],return_index=True); Q={}; bad={}; t1=time.time()
        for n,b,e in zip(u.astype(int),s,np.r_[s[1:],len(a)]):
            try: Q[int(n)]=fit(int(n),HM[int(n)],(a[b:e],t[b:e]))
            except Exception as x: bad[repr(x)[:40]]=bad.get(repr(x)[:40],0)+1
            if len(Q)==50 and lim<200: break
        g='out/'+os.path.basename(f)[:-4]+'.pkl'
        if lim<200: g='out/test.pkl'
        pickle.dump(Q,open(g+'.tmp','wb')); os.replace(g+'.tmp',g); q=list(Q.values()); print(f,len(q),'ok',bad,'chi2 scale median %.2f'%np.median([x['f'] for x in q]),'dropped share %.4f'%(sum(x['drop'] for x in q)/sum(x['n'] for x in q)),'drift error median %.1e AU/Myr'%np.median([x['sv'] for x in q]),'%.0f s'%(time.time()-t1),flush=True)
        if lim<200: break
