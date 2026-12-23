"""Every reported position of the family members out of the Minor Planet Center's bulk file (9 GB, June 2026). ground/NNN.npy per 50,000 numbers. usage: pull.py LIST.npy OUTDIR"""
import zlib,numpy as np,numba as nb,sys,os,time
B='F:/AsteroidPairs/bulk/'; O=sys.argv[2]+'/'; os.makedirs(O,exist_ok=True); L_=np.load(sys.argv[1]); L_=L_[:,0] if L_.ndim==2 else L_; WANT=np.zeros(1300000,bool); WANT[L_.astype(int)]=True
DT=np.dtype([('n','u4'),('t','f8'),('ra','f8'),('de','f8'),('st','u4'),('cat','u1'),('dg','u1')])
@nb.njit(cache=True)
def num(l,a,b):
    v=0; dot=-1; any_=False
    for i in range(a,b):
        c=l[i]
        if 48<=c<=57: v=v*10+(c-48); any_=True; dot+=1 if dot>=0 else 0
        elif c==46: dot=0
        elif c!=32: return -1.
    return v/10.**max(dot,0) if any_ else 0.
@nb.njit(cache=True)
def b62(c): return c-48 if c<=57 else c-55 if c<=90 else c-61
@nb.njit(cache=True)
def parse(L,W,on,ot,ora,ode,ost,oc,od):
    k=0
    for i in range(len(L)):
        l=L[i]; c=l[0]
        if c==126: n=620000+((b62(l[1])*62+b62(l[2]))*62+b62(l[3]))*62+b62(l[4])
        else: n=b62(c)*10000+int(num(l,1,5))
        if n<0 or n>=len(W) or not W[n]: continue
        c=l[14]
        if c in (115,118,86,114,82,120,88,83,79,70,87,119,81,113,84,116): continue
        y=int(num(l,15,19)); mo=int(num(l,20,22)); d=num(l,23,32)
        if y<1990 or d<1 or mo<1: continue
        if mo<=2: y-=1; mo+=12
        A=y//100; t=np.floor(365.25*(y+4716))+np.floor(30.6001*(mo+1))+d+2-A+A//4-1524.5
        ra=(num(l,32,34)+num(l,35,37)/60+num(l,38,44)/3600)*15; de=num(l,45,47)+num(l,48,50)/60+num(l,51,56)/3600
        if l[44]==45: de=-de
        dg=0
        for j in range(41,44): dg+=48<=l[j]<=57
        on[k]=n; ot[k]=t; ora[k]=ra; ode[k]=de; ost[k]=l[77]*65536+l[78]*256+l[79]; oc[k]=l[71]; od[k]=dg; k+=1
    return k
f=open(B+'NumObs.txt.gz','rb'); d=zlib.decompressobj(31); rest=b''; tot=0; t0=time.time(); cur=0; buf=[]; bad=0; nobs=0
def flush(c):
    global buf
    if buf: np.save(O+f'{c:03d}.npy',np.concatenate(buf)); buf=[]
N=2000000; o=[np.zeros(N,t) for t in ('u4','f8','f8','f8','u4','u1','u1')]
while True:
    q=f.read(1<<24)
    if not q: break
    while q:
        x=d.decompress(q); q=d.unused_data
        if q: d=zlib.decompressobj(31)
        x=rest+x; tot+=len(x)-len(rest); m=len(x)//81*81
        A=np.frombuffer(x,np.uint8,m).reshape(-1,81); rest=x[m:]
        if len(A) and not (A[:,80]==10).all(): raise SystemExit('lines out of step at %d'%tot)
        for b in range(0,len(A),N):
            k=parse(A[b:b+N],WANT,*o); 
            if not k: continue
            r=np.empty(k,DT); [r.__setitem__(nm,v[:k]) for nm,v in zip(DT.names,o)]; nobs+=k; c=r['n']//50000
            for u in np.unique(c):
                if u!=cur: flush(cur); cur=int(u)
                buf.append(r[c==u])
    if f.tell()%(1<<29)<(1<<24): print('%.1f GB read, %.1f GB text, %d kept, number %d, %.0f s'%(f.tell()/1e9,tot/1e9,nobs,int(r['n'][-1]) if nobs else 0,time.time()-t0),flush=True)
flush(cur); print('DONE',nobs,'%.0f s'%(time.time()-t0))
