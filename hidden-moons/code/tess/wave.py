from ecl import *
def sine(t,e,w,f): C=np.c_[np.cos(2*np.pi*f*t),np.sin(2*np.pi*f*t),np.ones(len(t))]; W=np.sqrt(w); x=np.linalg.lstsq(C*W[:,None],e*W,rcond=None)[0]; r0=e-(w*e).sum()/w.sum(); return (w*r0*r0).sum()-(w*(e-C@x)**2).sum(),np.hypot(x[0],x[1])
from collections import defaultdict
done=set(sys.argv[1:]); H=defaultdict(list)
for f in glob.glob('lc/*.pkl'): H[int(re.match(r'(\d+)_',os.path.basename(f)).group(1))].append(f)
rng=np.random.default_rng(2); D=json.load(open('wave.json')) if os.path.exists('wave.json') else {}
for n,fs in H.items():
    P=d[n]['P']; h=None
    try: h=float(LC[n]['P'])
    except Exception: h=sp.get(n)
    for f in sorted(fs):
        k=os.path.basename(f)[:-4]
        if k in D: continue
        L=pickle.load(open(f,'rb')); q=prep(L) if L is not None else None
        if q is None: D[k]=None; continue
        t,y,w=q; T=t[-1]-t[0]
        if T<8: D[k]=None; continue
        st=max(1.5,min(6,P)); 
        if h and h<16: c,fb,e,x=despin(t,y,w,24/h+np.linspace(-1.5/T,1.5/T,31),step=st)
        else: c,fb,e,x=despin(t,y,w,[1.],nh=0,step=st)
        s2=np.median((e*np.sqrt(w))**2)/.4549; w=w/s2; g=abs(e)*np.sqrt(w)<6; t,e,w=t[g],e[g],w[g]
        def best(p): return max(sine(t,e,w,2/p+u)[0] for u in np.linspace(-.3/T,.3/T,5))
        z=best(P); pp=np.exp(rng.uniform(np.log(.4),np.log(2.5),900))*P; pp=pp[abs(2/pp-2/P)>1.5/T][:400]; R=np.array([best(p) for p in pp]); fr=np.arange(1/T*1.5,6/P,1/(8*T)); pw=np.array([sine(t,e,w,u)[0] for u in fr]); j=pw.argmax(); b=box(t,e,w,P); Rb=np.array([box(t,e,w,p)[0] for p in rng.uniform(.7,1.4,200)*P]); D[k]=dict(n=n,V=float(np.nanmedian(L['V'])),T=T,P=P,h=h,wave=float(z),rank=int(1+(R>=z).sum()),med=float(np.median(R)),mx=float(R.max()),bestP=float(2/fr[j]),bestz=float(pw[j]),amp=float(sine(t,e,w,2/P)[1]),dip=float(b[0]),diprank=int(1+(Rb>=b[0]).sum()),depth=float(-b[3])); json.dump(D,open('wave.json','w')); v=D[k]
        print('%s%s V~%.1f days %.0f orbit %.4f d spin %s | wave at half the orbit: chi2 %.0f, rank %d/400 (random median %.0f, max %.0f), amplitude %.4f; strongest wave = orbit %.3f d (%.0f) | dip %.1f sigma rank %d/200 depth %.3f'%(k,'*' if d[n]['known'] else '',v['V'],T,P,h,z,v['rank'],v['med'],v['mx'],v['amp'],v['bestP'],v['bestz'],v['dip'],v['diprank'],v['depth']),flush=True)
