"""Second Hungaria test: new sample alone, then both. usage hun4.py [open]"""
import sys,numpy as np
from scipy.ndimage import label
P=np.load('hprop.npy'); X={int(r[0]):r for r in P}; w=(P[:,1]>1.87)&(P[:,1]<2.01); C=np.zeros((40,80)); np.add.at(C,((P[w,2]/.01).astype(int).clip(0,39),(P[w,3]/.01).astype(int).clip(0,79)),1); L,_=label(C>=8); FAM=L==L[7,35]
print('family cells',FAM.sum(),'asteroids in them',int(C[FAM].sum()))
T=np.load('combm.npy'); T=T[[int(n) in X for n in T[:,0]]]; q=np.array([X[int(n)] for n in T[:,0]]); a,e,s,H=q[:,1:].T; h=set(np.load('hlist.npy')[:,0].astype(int).tolist()); new=np.array([int(n) in h for n in T[:,0]]); infam=FAM[(e/.01).astype(int).clip(0,39),(s/.01).astype(int).clip(0,79)]; da=a-1.944; x=da/(.3e-4*10**(H/5)); out=((e<.03)|(e>.13)|(s<.31)|(s>.42))&~infam&(a>1.87)&(a<2.01); mem=infam&(abs(x)<=1)&(a>1.87)&(a<2.01)
def line(xx,v,sg,w,boot=400,seed=4):
    rng=np.random.default_rng(seed); w=w&np.isfinite(v)&(sg>0)&(abs(v/sg)<5); X_,V,S=xx[w],v[w],sg[w]
    def f(r): W=r/S**2; sw=W.sum(); m=(W*X_).sum()/sw; b=(W*(X_-m)*V).sum()/(W*(X_-m)**2).sum(); return b,(W*V).sum()/sw-b*m
    b0=f(np.ones(len(V))); B=np.array([f(rng.poisson(1.,len(V))) for _ in range(boot)]); return np.array([b0[0],B[:,0].std(),b0[1],B[:,1].std()])*1e4,len(V)
if __name__=='__main__':
    op='open' in sys.argv; print('measured',len(T),'new',new.sum(),'| members inside the V: first',(mem&~new).sum(),'new',(mem&new).sum(),'| outside V',(infam&(abs(x)>1)).sum(),'| non-members first',(out&~new).sum(),'new',(out&new).sum())
    def p(nm,xx,c,w):
        r,n=line(xx,T[:,c],T[:,c+1],w); print('  %-34s n %5d  error %.1f'%(nm,n,r[1])+('' if not op else '  slope %+.1f +- %.1f (%.1f)  at the centre %+.2f +- %.2f'%(r[0],r[1],r[0]/r[1],r[2],r[3]))); return r
    r1=p('NEW members',da,12,mem&new); r0=p('first members',da,12,mem&~new); r2=p('all members',da,12,mem); o=p('non-members, all',da,12,out); p('non-members, new',da,12,out&new)
    for nm,c in (('Gaia alone',6),('old data',8),('new data',10),('radial',18),('out of plane',20)): p('all members: '+nm,da,c,mem); p('NEW members: '+nm,da,c,mem&new)
    p('all members, e',e,12,mem); p('all members, sin i',s,12,mem)
    if op:
        k=r2[0]; print('age from all members: %.0f +- %.0f'%(1e4/k,1e4*r2[1]/k**2)); k=r2[0]-o[0]; er=np.sqrt(r2[1]**2+o[1]**2+(o[0]/2)**2); print('with the slope of the non-members taken off: %.1f +- %.1f -> %.0f +- %.0f million years'%(k,er,1e4/k,1e4*er/k**2))
