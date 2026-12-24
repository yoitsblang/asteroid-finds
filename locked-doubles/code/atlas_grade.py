"""frozen models (TESS + ZTF + Gaia, axis free) against ATLAS brightness. Free only: zero point per telescope and filter, phase curve. Rule written down 10:32 before looking"""
import sys,os,json,time; A0=sys.argv[:]; T0=time.time()
exec(open('F:/Lopside/sheet.py',encoding='utf8').read().split("P=[]\n")[0].replace("out=sys.argv[1]; NN=[int(x) for x in sys.argv[2].split(',')]; ",""))
exec(open('F:/Lopside/mklist.py',encoding='utf8').read().split("if __name__=='__main__':")[0]); FF=f'F:/Lopside/atlas/grade{A0[3]}_{A0[2]}.json'; R=json.load(open(FF)) if os.path.exists(FF) else {}
def resid(m,X): # robust straight fit of zero points and phase curve
    W=np.ones(len(m))
    for _ in range(30):
        c=np.linalg.lstsq(X*W[:,None],m*W,rcond=None)[0]; e=m-X@c; s=max(.02,1.4826*np.median(abs(e))); W=1/np.sqrt(1+(e/(2*s))**2)
    return e,s
def model(ns,N):
    sp,M_,z=ns['sp'],ns['M_'],ns['z']; E2Q,earth,kep,EL,pts,mat=[ns[k] for k in('E2Q','earth','kep','EL','pts','mat')]; jm=z['jd'].max(); D=json.load(open(f'F:/Lopside/atlas/{N}.json')); t=np.array([r[1] for r in D]); m=np.array([r[2] for r in D]); g=np.array([r[0]+str(r[3]) for r in D])
    ea=earth(t); s=kep(EL[N],t); d=np.linalg.norm(s-ea,axis=1); s=kep(EL[N],t-d*.0057755); e=s-ea; r_=np.linalg.norm(s,axis=1); d=np.linalg.norm(e,axis=1); al=np.degrees(np.arccos(np.clip((s*e).sum(1)/r_/d,-1,1))); s,e=s@E2Q.T,e@E2Q.T; S,O_=(-s/r_[:,None])@M_,(-e/d[:,None])@M_
    ph0=np.radians(sp['phi0'])+2*np.pi*(t-d*.0057755-sp['jd0'])/(sp['P']/24); U,c=np.unique(g,return_counts=True); ok=np.isin(g,U[c>=30]); U=U[c>=30]; X=np.c_[[g==u for u in U]].T.astype(float); X=np.c_[X,al/20,np.exp(-al/4)]; red=m-5*np.log10(r_*d); Y={}
    for key,(u,p,r) in ns['OUT'].items():
        Rr=ns['Rm'](u[2:4]); s_,o_=S@Rr,O_@Rr; ph=ph0+2*np.pi*(u[0]+u[1]*(t-2457200)/(jm-2457200)); L=-2.5*np.log10(np.maximum(mat(s_,o_,ph,ns['G'])@r[1],1e-12)); lo=0*L
        if p is not None: k,a,el,sh=p; lo=-2.5*np.log10(np.maximum(pts(ph-sh,s_,o_,k,a,el,30),1e-9)/np.maximum(pts(ph-sh,s_,o_,k,1e4,el,30),1e-9))
        Y[key]=(L,lo,ph,np.degrees(np.arcsin(o_[:,2])),np.degrees(np.arcsin(s_[:,2])))
    return t,red,X,ok,Y,g
if __name__=='__main__':
    LST=[o for o in O if o['cls']!='open' or o['known']][int(A0[3])::int(A0[2])]
    for o in LST:
        N=o['u']
        if str(N) in R or time.time()-T0>float(A0[1]): continue
        try:
            ns=load(N); t,red,X,ok,Y,g=model(ns,N); b=best(ns); E={}
            for k in('one','touch',b): L,lo,*_=Y[k]; E[k]=resid((red-L-lo)[ok],X[ok])
            s=E[b][1]; mis={('apart' if k==b else k):float(np.minimum((E[k][0]/s)**2,16).sum()) for k in E}; L,lo,*_=Y[b]; lo=lo[ok]; e=E[b][0]; y=e+lo; q=lo>.1; bs=[]
            nights=np.floor(t[ok][q]); un=np.unique(nights); f=lambda i:float((y[q][i]*lo[q][i]).sum()/(lo[q][i]**2).sum()); st=f(slice(None)) if q.any() else None
            if len(un)>3: rng=np.random.default_rng(1); ix={u:np.where(nights==u)[0] for u in un}; bs=[f(np.concatenate([ix[u] for u in rng.choice(un,len(un))])) for _ in range(300)]
            R[str(N)]=dict(cls=o['cls'],known=bool(o['known']),n=int(ok.sum()),s=float(s),mis=mis,loss=int(q.sum()),nights=int(len(un)),strength=st,err=float(np.std(bs)) if bs else None); json.dump(R,open(FF,'w')); r=R[str(N)]
            print(N,o['cls'],'known' if o['known'] else '','n %d scatter %.3f | one %.0f touching %.0f apart %.0f | loss points %d on %d nights, strength %s +- %s'%(r['n'],r['s'],mis['one'],mis['touch'],mis['apart'],r['loss'],r['nights'],'%.2f'%st if st is not None else '-','%.2f'%r['err'] if r['err'] else '-'),'%.0fs'%(time.time()-T0),flush=True)
        except Exception as x: print(N,repr(x)[:150],flush=True)
