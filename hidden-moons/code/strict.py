from circ import *
fn=sys.argv[1]; d=json.load(open(fn)); out={}; on=fn.replace('_cv','_strict'); C=[x for x in d if x['gap']>float(sys.argv[2])]; W={x['n'] for x in C}; R={}
for f in sorted(glob.glob('rows/*.npy')):
    X=np.load(f); n=X[:,0].astype(int)
    for k in W&set(np.unique(n).tolist()): R.setdefault(k,X[n==k])
for x in C:
    r=R[x['n']]; D=x['D']; s=sig(r,D); A=r[:,8:15]/s[:,None]; A=A/np.sqrt((A**2).sum(0)); y=r[:,7]/s; V=r[:,19:22]*(r[:,4]/s)[:,None]; t=r[:,1]-r[:,1].mean(); g=np.cumsum(np.r_[0,np.diff(r[:,1])>3]); T=np.ptp(t); pr=np.random.default_rng(5).permutation(g[-1]+1)%5; Ps=[]; e0=np.full(len(y),np.nan); e1=e0.copy()
    for k in range(5):
        w=pr[g]!=k; Q,_=np.linalg.qr(A[w]); yy=y[w]-Q@(Q.T@y[w]); F=np.arange(1/700,1/.3,1/(3*T)); q,b=cscan(t[w],Q,yy,V[w],F,E1,E2); best=None; oo=q.copy()
        for _ in range(12):
            j=oo.argmax(); oo[max(0,j-3):j+4]=0; z=cfit(t[w],Q,yy,V[w],F[j],PN[b[j]])
            if z[1]>0 and z[3]/greatest(D,1/z[1])<1.5 and (best is None or z[0]>best[0]): best=z
        if best is None: Ps.append(0); continue
        _,f,n,*_r=best; Ps.append(1/f); h=np.array([0,0,1.]) if abs(n[2])<.9 else np.array([1.,0,0]); a1=np.cross(h,n); a1/=np.linalg.norm(a1); b1=np.cross(n,a1); c,ss=np.cos(2*np.pi*f*t),np.sin(2*np.pi*f*t); X=np.c_[V@a1*c+V@b1*ss,V@b1*c-V@a1*ss]; x0=np.linalg.lstsq(A[w],y[w],rcond=1e-10)[0]; x1=np.linalg.lstsq(np.c_[A,X][w],y[w],rcond=1e-10)[0]; C_=np.linalg.pinv(A[w].T@A[w]); v=(~w)&(np.einsum('ij,jk,ik->i',A,C_,A)<1); e0[v]=y[v]-A[v]@x0; e1[v]=y[v]-np.c_[A,X][v]@x1
    m=np.isfinite(e1); same=sum(p>0 and abs(1/p-1/x['P'])*T<1.2 for p in Ps); a,b_=np.mean(np.minimum(e0[m]**2,100)),np.mean(np.minimum(e1[m]**2,100)); out[int(x["n"])]=(int(same),float(a),float(b_),[float(p) for p in Ps]); json.dump(out,open(on,'w')); print('%6d%s P %.4f same in %d of 5, hidden visits %.2f -> %.2f %s'%(x['n'],'*' if x['known'] else ' ',x['P'],same,a,b_,'' if same>=4 else np.round(Ps,3)),flush=True)
