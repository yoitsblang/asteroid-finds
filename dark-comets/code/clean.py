"""clean.py PART OF SECONDS: second, careful fit of every asteroid that stands out in any way (a fixed rule that knows nothing of spin or family place). Orbit repeated with ground and Gaia together; single Gaia transits that lie over 5 errors off the ground orbit are dropped. comb2/NNN.npy, same columns as comb.npy + number of Gaia transits dropped and largest one (mas)."""
import sys; ARGV=sys.argv[:]; sys.argv=['x']; from full import *; import full; from comb import sol as sol_; from lspk import pl
GF_={}; GI_={}
def gaiarows(n):
    if not GI_:
        for f in sorted(glob.glob('gaia/[hsynz][0-9][0-9][0-9].npy')):
            a=np.load(f,mmap_mode='r'); 
            for m in np.unique(np.array(a[:,0])): GI_.setdefault(int(m),f)
    f=GI_[n]
    if f not in GF_: 
        if len(GF_)>12: GF_.clear()
        GF_[f]=(np.load(f),np.load(f.replace('.npy','_t.npy')))
    a,t=GF_[f]; w=a[:,0]==n; a,t=a[w],t[w]; o=np.argsort(a[:,1],kind='stable'); return a[o],t[o]
def lst(M,cols,y=9): A=M[:,cols]; s=np.sqrt((A**2).sum(0))+1e-300; return np.linalg.lstsq(A/s,M[:,y],rcond=1e-15)[0]/s
def cleanfit(n,cut=2500.,full_out=False):
    q=find(n); c,i,e=IXg[n]; A=np.array(np.load(GF[c],mmap_mode='r')[i:e]); a,tt,O,b,nt=prep(A,CO); g_,tid=gaiarows(n); zz=Test(n,None,(g_,tid)); R=q['R']; sc=np.abs(R[:,:6]).max(0); d=np.zeros(7); d[:6]=np.linalg.lstsq(R[:,:6]/sc,R[:,9]+R[:,6]*q['A2'],rcond=None)[0]/sc; st=list(range(6)); keep=None; S=np.zeros_like(O); sun(tt,CC,INIT,LEN,DEG,S); rT0=zz.T
    # a Gaia orbit from few transits can miss the old positions by minutes of arc: first bring the orbit to the ground positions (plain robust fit), before anything is thrown away
    for _p in range(8):
        zz.D=q['D']; zz.t0,zz.x,zz.v,zz.A2=q['t0'],q['x']+d[:3],q['v']+d[3:6],0.; zz.rT=np.array([tt.min()-.1,tt.max()+.1]); zz.integrate(GMT,JM,tol=1e-10); zz.rT=np.zeros(0); tau=np.full(len(tt),.01)
        for _ in range(3): X,V,P=zz.at(tt-tau); tau=np.linalg.norm(X-O,axis=1)/173.1446326846693
        r=np.zeros((len(tt),2)); h=np.zeros((len(tt),2,9)); resid(X,P,O,S,a['ra'],a['de'],2*GMP[0]/C2,r,h); r-=b; m_=np.percentile(np.abs(r),90)
        if m_<2000: break
        rr=np.r_[r[:,0],r[:,1]]; hh=np.r_[h[:,0,:6],h[:,1,:6]]; w_=np.ones(len(rr)); sh=np.sqrt((hh**2).mean(0))
        for _ in range(15): x=np.linalg.lstsq(hh/sh*w_[:,None],rr*w_,rcond=1e-13)[0]/sh; e_=rr-hh@x; sg=max(200.,1.48*np.median(abs(e_))); w_=1/np.sqrt(1+(e_/(2*sg))**2)
        d[:6]+=x; d[6]=0.
    for it in range(10):
        zz.D=q['D']; zz.t0,zz.x,zz.v,zz.A2=q['t0'],q['x']+d[:3],q['v']+d[3:6],d[6]; zz.rT=np.array([tt.min()-.1,tt.max()+.1]); zz.integrate(GMT,JM,tol=1e-11); zz.rT=np.zeros(0); zz.residuals(); tau=np.full(len(tt),.01)
        for _ in range(3): X,V,P=zz.at(tt-tau); tau=np.linalg.norm(X-O,axis=1)/173.1446326846693
        r=np.zeros((len(tt),2)); h=np.zeros((len(tt),2,9)); resid(X,P,O,S,a['ra'],a['de'],2*GMP[0]/C2,r,h); r-=b; lim=[60000.,15000.,5000.][it] if it<3 else cut; g=(abs(r)<lim).all(1); o=nightly(a[g],tt[g],r[g],h[g],nt[g]); E=ground(o,np.zeros(9),lambda o:np.ones(len(o),bool))
        if E is None: raise ValueError('no ground nights')
        M=E[0]; z_=zz.o/zz.s; Hg=zz.h[:,:9]/zz.s[:,None]
        # orbit of the ground alone predicts Gaia; transits too far off are dropped, then a common fit and a 5-error rule
        x=lst(M,st); A_=M[:,:6]; s=np.sqrt((A_**2).sum(0)); Cg=np.linalg.pinv((A_/s).T@(A_/s))/np.outer(s,s)*max(1,E[2])**0; pe=np.sqrt(np.maximum(np.einsum('nk,kl,nl->n',zz.h[:,:6],Cg,zz.h[:,:6]),0)); e0=zz.o-zz.h[:,:6]@x; ok=abs(e0)<5*np.sqrt((zz.s*1.3)**2+pe**2); f=1.
        for _ in range(6):
            if ok.sum()<5: raise ValueError('few Gaia transits left')
            G=np.c_[Hg,z_][ok]/f; y=lst(np.r_[G,M],st+[6]); res=z_-Hg[:,:7]@y; f=max(1.,np.sqrt(np.median(res[ok]**2)/.455*ok.sum()/max(ok.sum()-5,1)))   # scatter from the median, so that one wrong transit cannot hide itself
            ok2=(abs(res)<5*f)&(abs(e0)<5*np.sqrt((zz.s*1.3)**2+pe**2)+0)
            if (ok2==ok).all(): break
            ok=ok2
        f=max(f,np.sqrt((res[ok]**2).sum()/max(ok.sum()-5,1)))
        d+=y[:7]
        if it>4 and np.abs(y[:3]).max()*AU<3: break
    G=np.c_[Hg,z_][ok]/f; G=np.linalg.qr(np.r_[G,np.zeros((10,10))],mode='r'); G[:,9]+=G[:,6]*d[6]; k=q['k']; Z=np.zeros(9); fs=(lambda o:o[:,0]<T0G,lambda o:(o[:,0]>=T0G)&(o[:,1]!=X05),lambda o:o[:,1]==X05); E=[ground(o,Z,F) for F in fs]
    for e_ in E:
        if e_: e_[0][:,9]+=e_[0][:,6]*d[6]
    row=[n,q['a'],q['g'],q['D'],f,ok.sum()]; x,s,_=sol_([G],st+[6]); row+=[x*k,s*k]
    for L in ([0],[1],[0,1],[2],[0,1,2]):
        use=[G]+[E[i][0] for i in L if E[i]]
        if len(use)==1: row+=[np.nan]*2
        else: x,s,_=sol_(use,st+[6]); row+=[x*k,s*k]
    use=[G]+[E[i][0] for i in (0,1) if E[i]]
    for c in (7,8): x,s,_=sol_(use,st+[c]); row+=[x*k,s*k]
    row+=[E[0][1] if E[0] else 0,E[1][1] if E[1] else 0,E[2][1] if E[2] else 0,E[0][4] if E[0] else np.nan,E[1][4] if E[1] else np.nan,(~ok).sum(),abs(e0[~ok]).max() if (~ok).any() else 0.]
    return (row,o,G,E,zz,ok,e0,pe,(a,tt,r)) if full_out else row
def flagged(T):
    z=lambda j:np.nan_to_num(T[:,j]/T[:,j+1]); d=np.nan_to_num((T[:,8]-T[:,10])/np.hypot(T[:,9],T[:,11])); return (np.abs(np.c_[[z(j) for j in (6,8,10,12,14,18,20)]]).max(0)>3.5)|(abs(d)>3.5)|(np.nan_to_num(T[:,25])>2)|(np.nan_to_num(T[:,26])>2)|(T[:,4]>2)
if __name__=='__main__':
    if len(ARGV)>1 and ARGV[1]=='one':
        for n in ARGV[2:]:
            r=cleanfit(int(n)); print(n,'D %.1f'%r[3],'Gaia transits kept',r[5],'dropped',r[27],'worst %.0f mas'%r[28],'| push in errors: Gaia %+.1f old %+.1f new %+.1f ground %+.1f radial %+.1f normal %+.1f'%tuple(r[j]/r[j+1] for j in (6,8,10,12,18,20)),'| ground: %+.1e +- %.1e AU/Myr, sunlight at most %.1e'%(r[12],r[13],6e-4/r[3]))
        sys.exit()
    part,of,lim=int(ARGV[1]),int(ARGV[2]),float(ARGV[3]); os.makedirs('comb2',exist_ok=True); t0=time.time(); T=np.load('comb.npy'); have=set()
    for f in glob.glob('comb2/*.npy'): have.update(np.load(f)[:,0].astype(int).tolist())
    npos=np.array([IXg[int(n)][2]-IXg[int(n)][1] if int(n) in IXg else 0 for n in T[:,0]]); few=(npos>=60)&((T[:,22]+T[:,23]<.17*npos)); print('few nights kept:',int(few.sum())); L=[int(n) for n in T[flagged(T)|few,0] if int(n)%of==part and int(n) not in have]; print(len(L),'to do of',len(T),flush=True); W=[]; bad=0
    for n in L:
        if time.time()-t0>lim: break
        try: W.append(cleanfit(n))
        except Exception as E_: bad+=1; W.append([n]+[np.nan]*28); print(n,repr(E_)[:90]) if bad<8 else 0
    if W: np.save('comb2/%d_%d.npy'%(int(time.time()),part),np.array(W,float)); print(len(W),'done, failed',bad,'%.0f s'%(time.time()-t0))
