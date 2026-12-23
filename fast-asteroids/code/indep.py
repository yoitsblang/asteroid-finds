"""Separate check of a spin, sharing no code with the search: distances from JPL Horizons, plain least squares, plus a rank-based folding test. usage: indep.py n P [n P ...]"""
import sys,urllib.request,urllib.parse,json,re,os,numpy as np
def horizons(n,jd):
    f=f'F:/AsteroidPairs/fast/indep/{n}.npy'
    if os.path.exists(f): return np.load(f)
    out=[]
    for i in range(0,len(jd),200):
        txt="!$$SOF\nCOMMAND='%d;'\nOBJ_DATA='NO'\nMAKE_EPHEM='YES'\nEPHEM_TYPE='OBSERVER'\nCENTER='500@399'\nTLIST=%s\nTLIST_TYPE='JD'\nTIME_TYPE='UT'\nQUANTITIES='19,20,24'\nCSV_FORMAT='YES'\nCAL_FORMAT='JD'\nEXTRA_PREC='YES'\n!$$EOF\n"%(n,'\n'.join("'%.6f'"%x for x in jd[i:i+200]))
        b='----x\r\nContent-Disposition: form-data; name="format"\r\n\r\ntext\r\n----x\r\nContent-Disposition: form-data; name="input"; filename="in.txt"\r\nContent-Type: text/plain\r\n\r\n'+txt+'\r\n----x--\r\n'
        r=urllib.request.urlopen(urllib.request.Request('https://ssd.jpl.nasa.gov/api/horizons_file.api',b.encode(),{'Content-Type':'multipart/form-data; boundary=--x'}),timeout=90).read().decode()
        if '$$SOE' not in r: raise SystemExit('Horizons: '+r[:600])
        for l in r.split('$$SOE')[1].split('$$EOE')[0].strip().split('\n'):
            c=[x.strip() for x in l.split(',')]; v=[x for x in c if re.fullmatch(r'-?\d+\.\d+(E[+-]?\d+)?',x)]; out.append([float(x) for x in v[:6]])     # jd, r, rdot, delta, deldot, phase
    a=np.array(out); np.save(f,a); return a
def load(n):
    a=np.load('F:/AsteroidPairs/bulk/phot/%03d.npy'%(n//50000),mmap_mode='r'); N=np.array(a['n']); i=np.searchsorted(N,[n,n+1]); return np.array(a[i[0]:i[1]])
def season_groups(a,h):
    m=a['m'].astype(float)-5*np.log10(h[:,1]*h[:,3])-.03*h[:,5]; t=h[:,0]-h[:,3]*499.004784/86400; o=np.argsort(t); t,m,b,s=t[o],m[o],a['b'][o],a['s'][o]; sea=np.cumsum(np.r_[0,np.diff(t)>50]); G=[]
    for q in np.unique(sea):
        for sb in {(x,y) for x,y in zip(s[sea==q],b[sea==q])}:
            k=(sea==q)&(s==sb[0])&(b==sb[1]); 
            if k.sum()<8: continue
            y=m[k]; al=h[o][k][:,5]; d=y-np.median(y); g=abs(d)<3*max(1.4826*np.median(abs(d)),.03)
            if g.sum()>=8: G.append((q,sb,t[k][g],y[g]))
    return G
def power(G,fs):
    """sum over seasons of chi2 drop / noise, waves at each f; one zero point per survey+band+season, one height and phase per season"""
    P=np.zeros(len(fs))
    for q in {g[0] for g in G}:
        g=[x for x in G if x[0]==q]; t=np.concatenate([x[2] for x in g]); e=np.concatenate([(x[3]-x[3].mean())/x[3].std() for x in g]); j=np.concatenate([np.full(len(x[2]),i) for i,x in enumerate(g)]); n=len(t); w=np.concatenate([np.full(len(x[2]),1/x[3].std()) for x in g])
        if n<14: continue
        for k,f in enumerate(fs):
            c=np.cos(2*np.pi*f*(t-t[0]))*w; s=np.sin(2*np.pi*f*(t-t[0]))*w
            for i in range(len(g)):   # remove zero point (weights equal inside a group)
                z=j==i; c[z]-=c[z].mean(); s[z]-=s[z].mean()
            A=np.array([[c@c,c@s],[c@s,s@s]]); y=np.array([c@e,s@e]); x=np.linalg.solve(A+1e-9*np.eye(2),y); P[k]+=-.5*(n-len(g)-2)*np.log(max(1-(y@x)/(e@e),1e-6))
    return P
if __name__=='__main__':
    V=sys.argv[1:]
    for n,P in zip(V[::2],V[1::2]):
        n=int(n); f=48/float(P); a=load(n); a=a[a['t']>2455400]; h=horizons(n,a['t']); assert len(h)==len(a) and abs(h[:,0]-a['t']).max()<2e-5,(len(h),len(a)); G=season_groups(a,h); T=max(np.ptp(g[2]) for g in G); df=1/(5*T)
        near=np.arange(f-3.2,f+3.2,df); p=power(G,near); i=int(p.argmax()); r=np.random.default_rng(5); far=np.concatenate([np.arange(x,x+1,df) for x in r.uniform(1,150,25)]); pf=power(G,far); k=abs(far-near[i])>4; print('%d search P %.5f | separate code: best P %.5f h (f %.4f) S %.1f, best of 25 other 1/day pieces %.1f (at %.2f), points %d groups %d'%(n,float(P),48/near[i],near[i],p[i],pf[k].max(),far[k][pf[k].argmax()],sum(len(g[2]) for g in G),len(G)),flush=True)
