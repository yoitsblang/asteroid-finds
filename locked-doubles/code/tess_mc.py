import sys; FN=sys.argv[1]; NIT=int(sys.argv[2]); sys.argv=['x',FN]; src=open('F:/Lopside/tess/two.py',encoding='utf8').read(); 
if not __import__('os').path.exists(f'F:/Lopside/tess/two_{FN}.pkl'): exec(src)
else:
    a,b=src.split("if __name__=='__main__':"); body='\n'.join(l[4:] for l in b.split('\n')); exec(a); exec(body.split("    t0=time.time()")[0].split("t0=time.time()")[0]); best=pickle.load(open(f'F:/Lopside/tess/two_{FN}.pkl','rb'))['best']
import time; T0=time.time(); rng=np.random.default_rng(int(__import__('os').environ.get('SEED','1'))); n=len(F); sc=max(1,best[0][0]/(n-6)); O=np.array([1.,0,0]); out=[]; nw=12; W=[np.array(best[i%min(3,len(best))][1:])*(1+.02*rng.normal(size=5)) for i in range(nw)]; C=[cost(w,20) for w in W]; acc=0
for it in range(NIT):
    for i in range(nw):
        j=rng.integers(nw-1); j+=j>=i; z=((1+rng.random())**2)/2; p=W[j]+z*(W[i]-W[j]); 
        if p[0]>1: continue
        c=cost(p,20)
        if np.log(rng.random())<4*np.log(z)-(c-C[i])/2/sc: W[i],C[i]=p,c; acc+=1
    if it>NIT//3 and it%4==0: out+=[w.copy() for w in W]
P=np.array(out); a3=P[:,1]**3; rho=3*np.pi*a3/(6.674e-11*(d['P']*3600)**2)/1000; k=P[:,0]; w48=np.linspace(0,2*np.pi,24,endpoint=False); off=np.array([100*lc2(w48,O,O,q[0],q[1],q[2],16,False)[1].mean() for q in P[::max(1,len(P)//400)]]); g=lambda x:'%.2f (%.2f to %.2f)'%tuple(np.percentile(x,[50,16,84])); print(FN,'accepted %.2f'%(acc/NIT/nw),'| size ratio',g(k),'| distance',g(P[:,1]),'R | long/short',g(1/P[:,2]),'| density',g(rho),'| foretold offset % ',g(off),'| measured %.1f +- %.1f'%(100*np.hypot(d['l']['x'],d['l']['y']),100*np.sqrt((d['l']['cov'][0]+d['l']['cov'][2])/2)),'| %.0f s'%(time.time()-T0)); pickle.dump(dict(P=P,rho=rho,off=off),open(f'F:/Lopside/tess/mc_{FN}.pkl','wb'))
