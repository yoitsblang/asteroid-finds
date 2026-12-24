"""controls: is the jitter tied to crowded sky, date, field of view?"""
from search import *
import mrows as M
o=np.load('jit.npy'); n=o[:,0].astype(int); c=o[:,2]/(o[:,1]-7); w=(o[:,5]>1.7)&(o[:,5]<4.2)&(o[:,3]<20)&(o[:,4]<18.2); JJ=set(n[w&(c>2.5)].tolist()); QQ=set(n[w&(c<1.3)].tolist()); rng=np.random.default_rng(1); QQ=set(rng.choice(sorted(QQ),1200,replace=False).tolist()); X={}
for f in M.files():
    a=np.array(np.load(f,mmap_mode='r')[:,0]).astype(int); h=[k for k in np.unique(a) if (k in JJ or k in QQ) and k not in X]
    if not h: continue
    A=np.load(f); T=np.load(f.replace('.npy','_t.npy')); s=np.lexsort((A[:,1],A[:,0])); A,T=A[s],T[s]
    for k in h:
        z=A[:,0]==k; q=M.rows(int(k),A[z],T[z])
        if q is None: continue
        g=A[z]; ok=(g[:,20]!=1)&np.isfinite(g[:,2])&np.isfinite(g[:,4])&np.isfinite(g[:,19]); g,tt=g[ok],T[z][ok]; U,fi=np.unique(tt,return_index=True)
        if len(U)!=len(q): continue
        Q,y,V,s=base(q,dia(k)); ra,de=np.radians(g[fi,2]),np.radians(g[fi,3]); sb=np.sin(np.radians(27.1284))*np.sin(de)+np.cos(np.radians(27.1284))*np.cos(de)*np.cos(ra-np.radians(192.8595)); X[int(k)]=np.c_[np.full(len(U),k),q[:,1],y,s,np.degrees(np.arcsin(sb)),(U.astype(np.int64)>>15)&3,q[:,6]]
R=np.concatenate(list(X.values())); np.save('ctrl.npy',R); j=np.isin(R[:,0].astype(int),list(JJ)); print(len(JJ),'jittery',len(QQ),'quiet; rows',len(R),'field codes',np.unique(R[:,5],return_counts=True))
for nm,s in (('jittery',j),('quiet',~j)):
    print(nm,'mean square by galactic latitude:',' '.join('%d-%d: %.2f'%(x,y,np.mean(np.minimum(R[s&(abs(R[:,4])>=x)&(abs(R[:,4])<y),2]**2,50))) for x,y in ((0,5),(5,10),(10,20),(20,40),(40,60),(60,90))),'| share of passages under 10 deg %.3f'%(abs(R[s,4])<10).mean())
    print('   by field:',[(int(v),round(np.minimum(R[s&(R[:,5]==v),2]**2,50).mean(),2),round(R[s&(R[:,5]==v),2].mean(),3)) for v in np.unique(R[:,5])],'| by year:',[(2014.6+i,round(np.minimum(R[s&(abs((R[:,1]-2451545)/365.25+2000-2014.9-i*.7)<.35),2]**2,50).mean(),2)) for i in range(8)])
