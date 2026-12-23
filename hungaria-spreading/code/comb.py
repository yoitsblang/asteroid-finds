"""Per asteroid: drift v = da/dt from Gaia alone and with each group of ground telescopes, and the two control pushes. Uses out/, night/, grade.pkl. Writes comb.npy. Prints only error sizes and scatter, never the sign of anything against the family place."""
import glob,pickle,os,sys,time,numpy as np; from grade import key,yr2,kbin
C=pickle.load(open('grade.pkl','rb')); X05=ord('X')*65536+ord('0')*256+ord('5'); T0G=2456863-2451545   # Gaia's first asteroid positions, July 2014
def ground(o,d,sel):
    """whitened rows [9 partials | measured] of the chosen nights; d: parameter shift that moves the reference to the Gaia fit"""
    o=o[np.isfinite(o[:,4])&sel(o)]
    if len(o)<3: return None
    q=key(o)*32+yr2(o[:,0]); g=[C.get(int(x)) for x in q]; w=np.array([x is not None for x in g]); 
    if w.sum()<3: return None
    o=o[w]; g=[x for x in g if x is not None]; q=q[w]; kb=kbin(o[:,3]); yy=q*64+(np.floor(o[:,0]/365.25).astype(np.int64)+30)%64; A=[];z2=[]
    for j in (0,1):
        s=np.array([x['s'][k,j] for x,k in zip(g,kb)]); b=np.array([x['b'][j] for x in g]); r=o[:,4+j].astype(float)-np.array([x['m'][j] for x in g]); h=o[:,6+9*j:15+9*j].astype(float); r=r-h@d; A.append((r,h,s,b)); z2.append(np.clip(r/np.hypot(s,b),-3,3)**2)
    f=max(.7,np.sqrt(np.mean(np.concatenate(z2))/.973)) if len(o)>=10 else 1.; out=[]; nd=0
    for r,h,s,b in A:
        s=s*f; ok=abs(r)<4*np.hypot(s,b); nd+=(~ok).sum(); r,h,s,b,y=r[ok],h[ok],s[ok],b[ok],yy[ok]; p=np.argsort(y,kind='stable'); r,h,s,b,y=r[p],h[p],s[p],b[p],y[p]; c=np.r_[0,np.nonzero(np.diff(y))[0]+1,len(y)]
        for a,e in zip(c,c[1:]):
            si=1/s[a:e]; v=si*b[a:e]; q=v@v; k=(1-1/np.sqrt(1+q))/q; M=np.c_[h[a:e],r[a:e]]*si[:,None]; out.append(M-k*np.outer(v,v@M))
    M=np.concatenate(out); return np.linalg.qr(np.r_[M,np.zeros((10,10))],mode='r'),len(o),f,nd,(M[:,9]**2).mean()
def sol(Rs,cols):
    M=np.concatenate(Rs); A=M[:,cols]; sc=np.sqrt((A**2).sum(0))+1e-300; U,S,V=np.linalg.svd(A/sc,full_matrices=False); x=(V.T@((U.T@M[:,9])/S))/sc; s=np.sqrt(((V.T/S)**2).sum(1))/sc; return x[-1],s[-1],((M[:,9]-A@x)**2).sum()
if __name__=='__main__':
    os.makedirs('comb',exist_ok=True); part,of=(int(sys.argv[1]),int(sys.argv[2])) if len(sys.argv)>2 else (0,1); lim=float(sys.argv[3]) if len(sys.argv)>3 else 1e9; t0=time.time(); from lspk import pl,GMP; GM0=GMP[0]
    for f in sorted(glob.glob('night/[hsyz]*.pkl')):
        cf='comb/'+os.path.basename(f)[:-4]+'.npy'; T=[]
        if int(cf[-7:-4])%of!=part or time.time()-t0>lim or (os.path.exists(cf) and os.path.getmtime(cf)>max(os.path.getmtime(f),os.path.getmtime('grade.pkl'))): continue
        P=pickle.load(open('out/'+os.path.basename(f),'rb')); N=pickle.load(open(f,'rb'))
        DX={int(r[0]):r[1:] for r in np.load(f[:-4]+'_d.npy')} if os.path.exists(f[:-4]+'_d.npy') else {}
        for n,q in P.items():
            R=q['R'].copy(); sc=np.abs(R[:,:6]).max(0); d=np.linalg.lstsq(R[:,:6]/sc,R[:,9]+R[:,6]*q['A2'],rcond=None)[0]/sc   # reference: Gaia orbit without drift
            d=d+DX.get(n,0); G=R.copy(); G[:,9]=R[:,9]+R[:,6]*q['A2']-R[:,:6]@d; st=[0,1,2,3,4,5]; k=q['k']; row=[n,q['a'],q['g'],q['D'],q['f'],q['n']]
            x,s,_=sol([G],st+[6]); row+=[x*k,s*k]; Z=np.zeros(9); o=N.get(n); E=[None]*3
            if o is not None: E=[ground(o,Z,lambda o:(o[:,0]<T0G)),ground(o,Z,lambda o:(o[:,0]>=T0G)&(o[:,1]!=X05)),ground(o,Z,lambda o:o[:,1]==X05)]
            for L in ([0],[1],[0,1],[2],[0,1,2]):
                use=[G]+[E[i][0] for i in L if E[i]]; 
                if len(use)==1: row+=[np.nan]*2
                else: x,s,_=sol(use,st+[6]); row+=[x*k,s*k]
            use=[G]+[E[i][0] for i in (0,1) if E[i]]
            for c in (7,8): x,s,_=sol(use,st+[c]); row+=[x*k,s*k]
            row+=[E[0][1] if E[0] else 0,E[1][1] if E[1] else 0,E[2][1] if E[2] else 0,E[0][4] if E[0] else np.nan,E[1][4] if E[1] else np.nan]
            h=q['x']-pl(q['t0'])[0][0]; w=q['v']-pl(q['t0'])[1][0]; m=np.cross(h,w); r_=np.linalg.norm(h); ev=np.cross(w,m)/GM0-h/r_; row+=list(m/np.linalg.norm(m))+[1/(2/r_-w@w/GM0)*(1-np.linalg.norm(ev))]; T.append(row)
        np.save(cf,np.array(T)); print(cf,len(T),'%.0f s'%(time.time()-t0),flush=True)
    if of>1: sys.exit()
    T=np.concatenate([np.load(f) for f in sorted(glob.glob('comb/*.npy'))]); T=T[np.unique(T[:,0],return_index=True)[1]]; np.save('comb.npy',T[:,:27]); np.save('normal.npy',T[:,[0,27,28,29,30]]); print(len(T),'asteroids'); nmS=['Gaia','+old','+new','+old+new','+Rubin','all','radial','normal']
    for j,nm in enumerate(nmS): v,s=T[:,6+2*j],T[:,7+2*j]; w=np.isfinite(v)&(s>0); z=v[w]/s[w]; print('%-9s %6d  error median %.1e  scatter of value/error: 68%% %.2f, rms(clipped 5) %.2f, over 5: %d'%(nm,w.sum(),np.median(s[w]),np.percentile(abs(z),68),np.sqrt(np.mean(np.clip(z,-5,5)**2)),(abs(z)>5).sum()))
    print('ground chi2 per number old %.2f new %.2f'%(np.nanmedian(T[:,25]),np.nanmedian(T[:,26])))
