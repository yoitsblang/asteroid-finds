import numpy as np
O=np.load('clock/all.npy'); nm=lambda s:chr(int(s)//65536)+chr(int(s)//256%256)+chr(int(s)%256); n,c,e,ra,era,de,ede,h0,f0,h1,f1=O[:,2:13].T
ok=(abs(c)>=1)&(abs(c)>=8*e)&(ra*c>0)&(de*c>0)&(abs(ra)>3*era)&(abs(de)>3*ede)&((abs(ra-de)<3*np.hypot(era,ede))|(abs(ra-de)<.25*abs(c)))&(abs(h0-h1)<3*np.hypot(f0,f1)); print(len(O),'station-years,',len(np.unique(O[:,0])),'stations; off:',ok.sum(),'station-years at',len(np.unique(O[ok,0])),'stations; nights in them',int(n[ok].sum()),'of',int(n.sum()))
for s in np.unique(O[ok,0]):
    w=O[:,0]==s; print(nm(s),'; '.join('%d %+.1f+-%.1f%s (%d)'%(r[1],r[3],r[4],'*' if k else '',r[2]) for r,k in zip(O[w],ok[w])))
np.save('clock/ok.npy',ok); g=(e<.15); print('error under 0.15 s: ',g.sum(),' of them within 0.5 s of zero:',(abs(c[g])<.5).sum(),' within 1:',(abs(c[g])<1).sum())
