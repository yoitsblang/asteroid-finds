import io,contextlib,numpy as np,csv,json
with contextlib.redirect_stdout(io.StringIO()): from test import *
rng=np.random.default_rng(5); ok=(abs(x)<=1)&inb; v,s=T[:,12],T[:,13]; g=1/D*np.sqrt(2.5/a)
R={int(r[0]):r for r in list(csv.reader(open('dr4spin.csv')))[1:]}; O=np.load('normal.npy'); on={int(r[0]):r[1:4] for r in O}; e=np.radians(23.4392911); c=np.full(len(T),np.nan); ba=np.full(len(T),np.nan)
for i,n in enumerate(T[:,0].astype(int)):
    if n in R and n in on:
        r=R[n]; b,l=np.radians(float(r[3])),np.radians(float(r[2])); x_,y,z=np.cos(b)*np.cos(l),np.cos(b)*np.sin(l),np.sin(b); c[i]=np.sign(float(r[1]))*(np.array([x_,y*np.cos(e)-z*np.sin(e),y*np.sin(e)+z*np.cos(e)])@on[n]); ba[i]=float(r[5] or np.nan)
def mfit(cols,w,vv=v,ss=s,boot=200):
    w=w&np.isfinite(vv)&(abs(vv/ss)<5)
    for q in cols: w=w&np.isfinite(q)
    W=1/ss[w]**2; P=[proj(q[w],W,fam[w],H[w]) for q in cols]; V=proj(vv[w],W,fam[w],H[w]); P=np.array(P); n=w.sum()
    def so(r): A=np.einsum('in,jn,n->ij',P,P,r); return np.linalg.solve(A,(P*V*r).sum(1))
    k=so(W); B=np.array([so(W*rng.poisson(1.,n)) for _ in range(boot)]); return k,B.std(0),n
hu=fam==3; f=lambda k,e_:' '.join('%+.2f+-%.2f (%.1f)'%(1e4*p,1e4*q,p/q) for p,q in zip(k,e_))
da=a-2.5; poly=[da,da**2,da**3]
print('(b) K alone, without Hungaria:',f(*mfit([shape],ok&~hu)[:2])); k,e_,n=mfit([shape,*poly],ok&~hu); print('    with a cubic in a common to all families: K',f(k[:1],e_[:1]))
bins=[2.0,2.2,2.3,2.4,2.5,2.6,2.7,2.82,2.9,3.0,3.1,3.3]; 
hat=[np.clip(1-np.abs(np.interp(a,bins,np.arange(len(bins)))-j),0,1) for j in range(1,len(bins)-1)]; k,e_,n=mfit([shape,*hat],ok&~hu); print('    with a broken line in a (11 knots): K',f(k[:1],e_[:1]))
print('(d) members with a Gaia axis: K2 and K together'); 
for nm,w in (('all',ok),('Hungaria',ok&hu),('without Hungaria',ok&~hu)):
    A1=mfit([g*c],w); A2=mfit([shape],w&np.isfinite(c)); A3=mfit([g*c,shape],w); print('   %-17s n %5d | spin alone %s | place alone %s | together: spin, place %s'%(nm,A3[2],f(*A1[:2]),f(*A2[:2]),f(*A3[:2])))
for nm,w in (('Hungaria',ok&hu),('without',ok&~hu)):
    for lab,u in (('forward',c>.3),('backward',c<-.3)): r=mfit([shape],w&u); print('   %-9s only %-9s spinners: trend with place %s  n %d'%(nm,lab,f(*r[:2]),r[2]))
print('Hungaria: mean drift x size by spin side and place (1e-4), no constant removed')
for lab,u in (('forward',c>.3),('backward',c<-.3),('unknown',~np.isfinite(c))):
    for xl,xh in ((-1,-.5),(-.5,0),(0,.5),(.5,1)):
        w=ok&hu&u&(x>=xl)&(x<xh)&(abs(v/s)<5)
        if w.sum()>4: W=1/s[w]**2; ww=W*g[w]**2; print('   %-9s x %+.1f to %+.1f: v %+.2f +- %.2f  n %d  median D %.1f'%(lab,xl,xh,(W*v[w]).sum()/W.sum()*1e4,W.sum()**-.5*1e4,w.sum(),np.median(D[w])))
