"""Second, independent look at a candidate spin. p = share of equally wide fast windows (21.8 to 1000 per day) in which the other data set shows at least as strong a wave as at the candidate."""
from bulk import *; import csv,glob
G_='F:/GaiaDR4/data/sso/'; TCB0=2455197.5
def gaia_all():
    f=G_+'gaia.npy'
    if os.path.exists(f): return np.load(f)
    num={r['source_id']:int(r['number_mp'] or 0) for r in csv.DictReader(open(G_+'sso_source.csv',encoding='utf8'))}; R=[]
    for q in sorted(glob.glob(G_+'n*.csv')):
        for r in csv.reader(open(q)):
            if r[0][0]!='-': continue
            n=num.get(r[0],0)
            if n>0 and r[3] and r[4]: R.append((n,float(r[2]),float(r[3]),float(r[4]),float(r[5] or 0),float(r[6] or 0)))
    a=np.array(R,[('n','u4'),('t','f8'),('g','f8'),('gr','f8'),('ph','f4'),('fe','f4')]); a.sort(order=['n','t']); np.save(f,a); return a
def gaia_series(a):
    """a: Gaia rows (any number of asteroids, sorted). returns asteroid clock T, magnitude at unit distance with standard phase law, alpha, middle longitude"""
    j=TCB0+a['t']; tdb=j-1.550519768e-8*(j-2443144.5003725); rd=10**((a['g']-a['gr'])/5); T,r,d,al,pab=solve(a['n'].astype(np.int64),tdb,0,rd,2456500.); return T,a['gr']-hg(al),al,pab
@nb.njit(cache=True,fastmath=True)
def coh(t,y,w,al,ph,f0,df,nf,S):
    """coherent single wave over all years; ph = extra phase in turns (viewing direction). zero point and slope refitted at every frequency"""
    n=len(t); B=np.empty((n,2)); W=w.sum(); a1=al-(w*al).sum()/W; q=np.sqrt((w*a1*a1).sum()); a1/=max(q,1e-12); y0=y-(w*y).sum()/W; y0=y0-a1*(w*a1*y0).sum(); YY=(w*y0*y0).sum()
    for k in range(nf):
        f=f0+k*df; C=0.;Q=0.;CA=0.;QA=0.;CC=0.;SS=0.;CS=0.;YC=0.;YS=0.
        for i in range(n):
            x=f*t[i]+ph[i]; x=2*np.pi*(x-np.floor(x)); c=np.cos(x); s=np.sin(x); u=w[i]; C+=u*c;Q+=u*s;CA+=u*c*a1[i];QA+=u*s*a1[i];CC+=u*c*c;SS+=u*s*s;CS+=u*c*s;YC+=u*y0[i]*c;YS+=u*y0[i]*s
        CC-=C*C/W+CA*CA;SS-=Q*Q/W+QA*QA;CS-=C*Q/W+CA*QA; D=max(CC*SS-CS*CS,1e-3*CC*SS+1e-12); p=(YC*YC*SS+YS*YS*CC-2*YC*YS*CS)/(D*YY); S[k]=-.5*(n-4)*np.log(1-min(max(p,0.),.9999))
def gaia_test(T,m,al,pab,f,hw,nwin=1000,seed=0,verbose=False):
    """window half width hw (per day). returns S at the candidate, p, best f, number of points"""
    k=np.ones(len(T),bool)
    for _ in range(6):
        if k.sum()<8: return None
        A=np.c_[np.ones(len(T)),al]; c=np.linalg.lstsq(A[k],m[k],rcond=None)[0]; e=m-A@c; s=max(1.4826*np.median(abs(e[k]-np.median(e[k]))),.02); k=abs(e)<4*s
    T,m,al,pab=T[k],m[k],al[k],pab[k]; n=len(T)
    if n<12: return None
    T=T-T.mean(); w=np.ones(n)/n; span=np.ptp(T); df=1/(4*span); nf=max(int(2*hw/df),1); S=np.empty(nf); L=np.unwrap(pab)/np.pi
    def best(f):
        b=(-1,0,0)
        for sg in(-1,1):
            coh(T,m,w,al,sg*L,f-hw,df,nf,S); i=int(S.argmax()); b=max(b,(float(S[i]),f-hw+i*df,sg))
        return b
    b=best(f); r=np.random.default_rng(seed); z=np.array([best(x)[0] for x in r.uniform(FAST,1000,nwin)]); return dict(S=b[0],f=b[1],sg=b[2],n=n,p=float((1+(z>=b[0]).sum())/(1+nwin)),med=float(np.median(z)),top=float(z.max()),span=float(span))
def survey_test(T,m,al,key,f,hw):
    """each survey family alone"""
    o={}
    for fam in np.unique(key//256):
        k=key//256==fam
        if k.sum()<25: continue
        g=prep(T[k],m[k],al[k],key[k],maxspan=160.,nmin=8)
        if g[5]==0 or len(g[0])<25: continue
        f0,df,S=run_scan(g,over=4.); kf=int((FAST-f0)/df); W=max(int(2*hw/df),1); z=S[kf:kf+(len(S)-kf)//W*W].reshape(-1,W).max(1); a=max(int((f-hw-f0)/df),0); s=float(S[a:a+W+1].max()); i=a+int(S[a:a+W+1].argmax()); o[SVN[fam]]=dict(S=s,f=f0+i*df,n=len(g[0]),p=float((1+(z>=s).sum())/(1+len(z))),rank=int((z>s).sum()),top=float(z.max()))
    return o
_C={}
def ground(n):
    c=n//50000
    if c not in _C: _C[c]=np.load(PH+f'{c:03d}.npy',mmap_mode='r'); _C[c,'n']=np.array(_C[c]['n'])
    i=np.searchsorted(_C[c,'n'],[n,n+1]); return reduce(np.array(_C[c][i[0]:i[1]]))
