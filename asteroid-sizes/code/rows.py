"""rows.py PART OF [LIMIT_SECONDS]: diameter from the light-centre shift in Gaia DR4 positions alone. One row per asteroid -> fit/PP.npy. Columns: n, S km, error, S90 km, error, S from even passages, error, odd, error, scatter factor f, passages used, dropped, G, mean phase angle (deg), mean distance (AU), correlation of S with the orbit (0-1), assumed D for the shape noise, chi2 without S minus chi2 with S, a (AU)"""
import sys,os,glob,json,time,numpy as np; sys.path[:0]=['F:/Yark','F:/Masses']; os.chdir('F:/Masses')
from yfit import *; os.chdir('F:/Rulers'); JM=np.zeros(0,np.int64)
S0={int(k):v for k,v in json.load(open('sizes.json'))['d'].items()}
def D0(n): v=S0[n]; return v[1] if v[1] else 1329/np.sqrt(.12)*10**(-v[0]/5)
def rows(z,Dk):
    """per passage: residual (light centre off), partials of the orbit, of S and of S90, error"""
    z.D=1.; u,D,P,ph,al=z.look(z.T,z.O); q=np.cross(u,ph); r1=((z.U-u)*z.A).sum(1)/MAS; H=np.c_[np.einsum('nvk,nk->nv',P[:,:6],z.A)/D[:,None]/MAS,(ph*z.A).sum(1)/MAS,(q*z.A).sum(1)/MAS]; o=[];h=[];s=[];X=[]
    for k in range(z.ng):
        w=np.nonzero(z.B==k)[0]; m=np.median(r1[w]); w2=w[abs(r1[w]-m)<5*np.sqrt(z.VR[w])+.3]; w2=w2 if len(w2) else w; W=1/z.VR[w2]; o.append((W*r1[w2]).sum()/W.sum()); h.append((W[:,None]*H[w2]).sum(0)/W.sum()); s.append(np.sqrt(1/W.sum()+np.median(z.VS[w2])+(.015*Dk/AU/D[w2].mean()/MAS)**2)); X.append([z.T[w2].mean(),1/W.sum(),np.median(z.VS[w2]),1/AU/D[w2].mean()/MAS,al[w2].mean(),len(w2)])
    z.X=np.array(X); return np.array(o),np.array(h),np.array(s),al,D
def lsq(A,y): c=np.sqrt((A**2).sum(0))+1e-300; U,V,W=np.linalg.svd(A/c,full_matrices=False); x=(W.T@((U.T@y)/V))/c; C=(W.T/V)@(W.T/V).T/c/c[:,None]; return x,C
def fit(n,g):
    Dk=D0(n); z=Test(n,None,g); f=1.; ok=None
    for it in range(6):
        z.integrate(PGM0,JM); o,h,s,al,D=rows(z,Dk); w=np.ones(len(o),bool) if it<2 else ok; x,C=lsq(h[w]/(s[w]*f)[:,None],o[w]/(s[w]*f)); e=(o-h@x)/s; m=np.median(abs(e))*1.4826 if it<2 else f; ok=abs(e)<5*max(m,1.)
        if ok.sum()<12: raise ValueError('few')
        f=max(1.,np.sqrt((e[ok]**2).sum()/(ok.sum()-8))); st=abs(x[:3]).max()*AU
        if st>1e6: raise ValueError('far')
        z.x+=x[:3]; z.v+=x[3:6]
        if it>=3 and st<1: break
    P,V=pl(z.t0); r=z.x-P[0]; v=z.v-V[0]; a=1/(2/np.linalg.norm(r)-v@v/GMP[0]); return np.c_[np.full(len(o),n),z.X,o,h,ok,np.full(len(o),z.gm),np.full(len(o),a)]   # n, t, var random, var systematic, mas per km, phase (rad), CCDs | residual, 6 orbit, S, S90 | kept, G, a
if __name__=='__main__':
    part,of=int(sys.argv[1]),int(sys.argv[2]); lim=float(sys.argv[3]) if len(sys.argv)>3 else 1e9; mn=float(sys.argv[4]) if len(sys.argv)>4 else 12.; mx=float(sys.argv[5]) if len(sys.argv)>5 else 1e9; os.makedirs('rows',exist_ok=True); t0=time.time(); tag=sys.argv[6] if len(sys.argv)>6 else 'a'; F=sorted(glob.glob('F:/Rulers/gaia/r*[0-9].npy')+glob.glob('F:/Masses/gaia/k*[0-9].npy')+glob.glob('F:/Yark/gaia/*[0-9].npy')); out=[]; bad={}; seen=set()
    done=set()
    for q in glob.glob('rows/*.npy'): done|=set(np.load(q)[:,0].astype(int).tolist())
    for f in F:
        a=np.load(f,mmap_mode='r'); nn=np.array(a[:,0]).astype(int); U=[int(n) for n in np.unique(nn) if n in S0 and n%of==part and n not in seen and n not in done and mn<=D0(int(n))<mx and D0(int(n))<1200]
        if not U: continue
        a=np.array(a); t=np.load(f.replace('.npy','_t.npy')); o=np.lexsort((a[:,1],a[:,0])); a,t=a[o],t[o]; b=np.searchsorted(a[:,0],U,'left'); e=np.searchsorted(a[:,0],U,'right')
        for n,i,j in zip(U,b,e):
            seen.add(n)
            try: out.append(fit(n,(a[i:j],t[i:j])))
            except Exception as x: bad[repr(x)[:40]]=bad.get(repr(x)[:40],0)+1
            if time.time()-t0>lim: break
        if out: np.save(f'rows/{tag}{part}.npy',np.concatenate(out))
        print(os.path.basename(f),len(out),bad,'%.0f s'%(time.time()-t0),flush=True)
        if time.time()-t0>lim: break
    print('DONE',len(out),bad)
