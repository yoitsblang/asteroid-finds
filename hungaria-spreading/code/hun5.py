import numpy as np,json
from hun4 import *
inn=mem; V,S=T[:,12],T[:,13]; g=lambda r:'slope %+5.1f +- %.1f (%.1f) n %d'%(r[0][0],r[0][1],r[0][0]/r[0][1],r[1]); Dk=1329/np.sqrt(.38)*10**(-H/5)
for nm,w in (('D under 0.8 km',Dk<.8),('0.8 to 1.1',(Dk>=.8)&(Dk<1.1)),('1.1 to 1.5',(Dk>=1.1)&(Dk<1.5)),('over 1.5',Dk>=1.5),('inner half',da<0),('outer half',da>0),('number even',T[:,0]%2==0),('number odd',T[:,0]%2==1),('low e',e<np.median(e[inn])),('high e',e>=np.median(e[inn])),('low sin i',s<np.median(s[inn])),('high sin i',s>=np.median(s[inn]))): print('%-16s'%nm,g(line(da,V,S,inn&w)))
for nm,w in (('|x| to 0.7',infam&(abs(x)<=.7)),('|x| to 1.3',infam&(abs(x)<=1.3)),('no V cut',infam),('box only core e .05-.10, sin i .33-.38',inn&(e>.05)&(e<.1)&(s>.33)&(s<.38)),('family edge (rest)',inn&~((e>.05)&(e<.1)&(s>.33)&(s<.38)))): print('%-40s'%nm,g(line(da,V,S,w&(a>1.87)&(a<2.01))))
w=inn&(abs(V/S)<5)&np.isfinite(V); rng=np.random.default_rng(3); C=np.c_[da,e,s,H][w]; C=C-C.mean(0)
def mf(c,r): A=np.c_[np.ones(w.sum()),C[:,c]]; W=r/S[w]**2; return np.linalg.solve(A.T@(W[:,None]*A),A.T@(W*V[w]))[1:]*1e4
for nm,c in (('a, sin i',[0,2]),('a, e, sin i, H',[0,1,2,3])): b=mf(c,np.ones(w.sum())); B=np.array([mf(c,rng.poisson(1.,w.sum())) for _ in range(300)]).std(0); print('%-16s'%nm,' '.join('%+.1f +- %.1f (%.1f)'%(p,q,p/q) for p,q in zip(b,B)))
X_,v,sg=da[w],V[w],S[w]; W=1/sg**2; f=lambda X_:1e4*(W*(X_-(W*X_).sum()/W.sum())*v).sum()/(W*(X_-(W*X_).sum()/W.sum())**2).sum(); sh=np.array([f(rng.permutation(X_)) for _ in range(5000)]); print('shuffled 5000: scatter %.1f largest %.1f, real %.1f'%(sh.std(),abs(sh).max(),f(X_)))
z=(v-1e-4*(line(da,V,S,inn)[0][2]+line(da,V,S,inn)[0][0]*X_))/sg; print('scatter about the line %.2f errors'%z.std(),'| curvature:',end=' ')
A=np.c_[np.ones(len(v)),X_,X_**2,X_**3]; M_=np.linalg.inv(A.T@(W[:,None]*A)); b=M_@(A.T@(W*v)); print('square %.1f errors, cube %.1f errors'%(b[2]/M_[2,2]**.5/z.std(),b[3]/M_[3,3]**.5/z.std()))
bins=[]
for k,ww in (('first',inn&~new),('new',inn&new),('out',out)):
    ed=np.quantile(da[ww],np.linspace(0,1,9 if k!='out' else 5)); 
    for lo,hi in zip(ed,ed[1:]):
        u=ww&(da>=lo)&(da<=hi)&(abs(V/S)<5); Wu=1/S[u]**2; bins.append((k,float((Wu*a[u]).sum()/Wu.sum()),float((Wu*V[u]).sum()/Wu.sum()*1e4),float(max(1,np.sqrt((((V[u]-(Wu*V[u]).sum()/Wu.sum())/S[u])**2).mean()))*1e4/np.sqrt(Wu.sum())),int(u.sum())))
json.dump(bins,open('hbins.json','w')); [print(b) for b in bins]
