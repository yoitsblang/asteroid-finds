"""All numbered asteroids of the Hungaria zone (proper a 1.8 to 2.06) with 12 or more Gaia rows that are not measured yet -> hlist.npy"""
import numpy as np
P=[]
for l in open('fam/proper_catalog24.tab'):
    q=l.split(); a=float(q[0])
    if a<2.08 and len(q)>11 and q[11].isdigit(): P.append((int(q[11]),a,float(q[2]),float(q[4]),float(q[8])))
P=np.array(P); np.save('hprop.npy',P); g=np.load('F:/GaiaDR4/data/sso/gaia.npy',mmap_mode='r'); n=np.array(g['n']); G=np.array(g['g']); m=np.isin(n,P[:,0]); u,c=np.unique(n[m],return_counts=True); med={k:np.nanmedian(G[m][n[m]==k]) for k in u[:0]}; C=dict(zip(u.tolist(),c.tolist()))
have=set(np.load('combm.npy')[:,0].astype(int).tolist())|set(np.load('zlist.npy')[:,0].astype(int).tolist())|set(np.load('members.npy')[:,0].astype(int).tolist()); cn=np.array([C.get(int(k),0) for k in P[:,0]])
print('zone',len(P),'with Gaia rows',(cn>0).sum(),'12 or more',(cn>=12).sum(),'8 or more',(cn>=8).sum()); w=(cn>=8)&~np.isin(P[:,0],list(have)); z=np.isin(P[:,0],np.load('zlist.npy')[:,0]); print('new',w.sum(),'; in the z list',z.sum())
L=np.c_[P[w,0],P[w,4],cn[w]]; zz=np.c_[P[z,0],P[z,4],cn[z]]; H=np.r_[zz,L]; H=H[np.argsort(-H[:,2])]; np.save('hlist.npy',H); print('hlist',len(H),'median H',np.median(H[:,1]),'rows',np.median(H[:,2])); e,s=P[:,2],P[:,3]; print('family box e .04-.12, sin i .33-.40:',((e>.03)&(e<.12)&(s>.32)&(s<.41)).sum())
