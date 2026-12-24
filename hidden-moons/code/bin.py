"""Test W part 1: known double asteroids at their published period against random periods"""
from circ import *
import mrows as M
def table_known():
    o={}
    for l in open('lit/bin3/data/binarytable.tab',encoding='latin-1'):
        g=lambda a,n:l[a-1:a-1+n].strip(); f=lambda a,n:(lambda v:np.nan if v in('','-') or -10.<float(v)<=-9.9 else float(v))(g(a,n))
        n=g(1,7)
        if not n.isdigit(): continue
        n=int(n); r=dict(n=n,name=g(9,16),type=g(62,3),Deff=f(83,7),k=f(100,7),kc=g(115,1),D1=f(117,8),spin=f(153,8),a=f(171,11),ac=g(193,1),P=f(195,11),dP=f(207,9),Pc=g(217,1),e=f(219,7),alb=f(236,6),rho=f(275,4),rhoc=g(286,1))
        if n not in o or (np.isnan(o[n]['P']) and r['P']==r['P']): o[n]=r
    return o
def getrows(W,name='bin'):
    import os
    fn='rows_%s.npy'%name
    if os.path.exists(fn): R=np.load(fn); return {int(n):R[R[:,0]==n] for n in np.unique(R[:,0])}
    idx={}; W=set(W)
    for f in M.files():
        a=np.array(np.load(f,mmap_mode='r')[:,0]).astype(int); h=[int(n) for n in np.unique(a) if int(n) in W and int(n) not in idx]
        if h:
            A=np.load(f); T=np.load(f.replace('.npy','_t.npy')); o=np.lexsort((A[:,1],A[:,0])); A,T=A[o],T[o]
            for n in h:
                w=A[:,0]==n; q=M.rows(n,A[w],T[w])
                if q is not None: idx[n]=q
    np.save(fn,np.concatenate(list(idx.values()))); return idx
def rf0(k): return [1]
if __name__=='__main__':
    K=table_known(); R=getrows(K); print(len(K),'known,',len(R),'with Gaia rows'); rng=np.random.default_rng(3); out=[]
    for n,k in K.items():
        if n not in R or not k['P']>0 or k['Pc'] in 'E' or k['type'] in('KBO','TNO','CEN','AMO','APO','ATE') or len(R[n])<25: continue
        D=k['Deff'] if k['Deff']>0 else dia(n)
        if D>40 or not len(rf0(k)): continue
        r=R[n]; Q,y,V,s=base(r,D); t=r[:,1]-r[:,1].mean(); T=np.ptp(t); f0=1/k['P']; dP=k['dP'] if k['dP']>0 else 10**-3.*k['P']; hw=3*min(dP,.01*k["P"])/k["P"]**2+.001; m=int(np.ceil(hw*T*4)); m=min(m,300); df=1/(4*T); off=df*np.arange(-m,m+1); o,b=cscan(t,Q,y,V,f0+off,E1,E2); j=o.argmax(); d,f,pn,rad,er,res=cfit(t,Q,y,V,f0+off[j],PN[b[j]])
        rf=rng.uniform(.7*f0,1.4*f0,900); rf=rf[abs(rf-f0)>2*hw]; ro=np.array([cscan(t,Q,y,V,x+off,E1,E2)[0].max() for x in rf[:max(40,min(300,15000//(2*m+1)))]]); p=(1+(ro>=o[j]).sum())/(1+len(ro)); c0=(y**2).sum(); out.append((n,p,o[j],np.median(ro),rad,er))
        print('%6d %-15s G %.1f D %5.1f k %.2f P %.4f+-%.4f N %d chi0/dof %.2f drop %.0f (random %.0f, greatest %.0f) rank %.3f R %.2f+-%.2f km, greatest possible %.2f'%(n,k['name'],r[0,17],D,k['k'],k['P'],dP,len(r),c0/(len(r)-7),o[j],np.median(ro),ro.max(),p,rad,er*rad,greatest(D,k['P'])),flush=True)
    o=np.array(out); np.save('bin.npy',o); print(len(o),'tested; rank under .01:',(o[:,1]<.01).sum(),'under .05:',(o[:,1]<.05).sum(),'under .5:',(o[:,1]<.5).sum())
