"""Hungaria members with a Gaia DR4 spin axis: does the drift go with the spin (sunlight must) or with the place whatever the spin (a false trend)?"""
import csv; from hun4 import *
V,S=T[:,12],T[:,13]; R={int(r[0]):r for r in list(csv.reader(open('dr4spin.csv')))[1:]}; O=np.concatenate([np.load(f) for f in ('normal.npy',)]); on={int(r[0]):r[1:4] for r in O}; ec=np.radians(23.4392911); c=np.full(len(T),np.nan); ba=c.copy()
for i,n in enumerate(T[:,0].astype(int)):
    if n in R and n in on:
        r=R[n]; b,l=np.radians(float(r[3])),np.radians(float(r[2])); x_,y,z=np.cos(b)*np.cos(l),np.cos(b)*np.sin(l),np.sin(b); c[i]=np.sign(float(r[1]))*(np.array([x_,y*np.cos(ec)-z*np.sin(ec),y*np.sin(ec)+z*np.cos(ec)])@on[n]); ba[i]=float(r[5] or np.nan)
print('members with a spin',(mem&np.isfinite(c)).sum(),'forward',(mem&(c>0)).sum(),'backward',(mem&(c<0)).sum()); Dk=1329/np.sqrt(.38)*10**(-H/5); ok=mem&np.isfinite(V)&(abs(V/S)<5)
def m(w): W=1/S[w]**2; k=(W*V[w]).sum()/W.sum()*1e4; f=max(1,np.sqrt((((V[w]-k*1e-4)/S[w])**2).mean())); return '%+.2f +- %.2f (n %d)'%(k,f*1e4/np.sqrt(W.sum()),w.sum())
for nm,sh in (('all shapes',np.ones(len(T),bool)),('elongated, b/a < .7',ba<.7)):
    print(nm); 
    for lab,u in (('forward',c>.3),('backward',c<-.3),('no spin known',~np.isfinite(c))):
        if lab=='no spin known' and nm!='all shapes': continue
        print('  %-14s inner side %-24s outer side %-24s'%(lab,m(ok&u&sh&(da<-.01)),m(ok&u&sh&(da>.01))),'| slope inside this group: %+.1f +- %.1f (n %d)'%(*line(da,V,S,ok&u&sh)[0][:2],line(da,V,S,ok&u&sh)[1]))
def fit(cols,w,B=300,rng=np.random.default_rng(3)):
    X=np.stack([np.ones(w.sum())]+[q[w] for q in cols],1); W=1/S[w]**2; so=lambda r:np.linalg.solve(X.T@((W*r)[:,None]*X),X.T@(W*r*V[w])); k=so(np.ones(w.sum())); b=np.array([so(rng.poisson(1.,w.sum())) for _ in range(B)]).std(0); return ' '.join('%+.2f +- %.2f'%(p*1e4,q*1e4) for p,q in zip(k[1:],b[1:]))
w=ok&np.isfinite(c); g_=1/Dk*np.sqrt(2.5/a); print('together: push by spin K2 (1 km), slope with place:',fit([c*g_,da],w),'| place alone',fit([da],w),'| spin alone',fit([c*g_],w))
for lab,u in (('forward',c>.3),('backward',c<-.3)): print('share of',lab,'on the outer side %.2f'%((ok&u&(da>.01)).sum()/max(1,(ok&u&(abs(da)>.01)).sum())))
