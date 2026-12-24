import io,contextlib,csv,numpy as np
with contextlib.redirect_stdout(io.StringIO()): from test import *
R={int(r[0]):r for r in list(csv.reader(open('dr4spin.csv')))[1:]}; O={int(r[0]):r[1:4] for r in np.load('normal.npy')}; M2=M[(abs(M[:,6])<1)&(abs(M[:,6])>.3)]; e=np.radians(23.4392911); L=[]
big=set(u[c>=100].tolist())
for r in M2:
    n=int(r[0]); 
    if n not in R or n not in O or int(r[1]) not in big: continue
    q=R[n]; l,b=np.radians(float(q[2])),np.radians(float(q[3])); x_,y,z=np.cos(b)*np.cos(l),np.cos(b)*np.sin(l),np.sin(b); g=np.sign(float(q[1]))*(np.array([x_,y*np.cos(e)-z*np.sin(e),y*np.sin(e)+z*np.cos(e)])@O[n]); L.append((n,r[1],r[6],g,float(q[11] or np.nan),float(q[5] or np.nan),float(q[4] or np.nan),r[5],q[7]!='',float(q[10] or 0),abs(float(q[1])),r[2]))
L=np.array(L,float); np.save('spinq.npy',L); x_,g,nt,ba,pe,H_,two,fl,per,ap=L[:,2],L[:,3],L[:,4],L[:,5],L[:,6],L[:,7],L[:,8],L[:,9],L[:,10],L[:,11]; w0=abs(g)>.2; ag=np.sign(x_)==np.sign(g); s=lambda w:'%.3f +- %.3f (%d)'%(ag[w].mean(),np.sqrt(.25/max(1,w.sum())),w.sum())
print('members',len(L),'| all with |cos|>.2',s(w0),'| two solutions given',s(w0&(two>0)),'one',s(w0&(two==0))); print('flags',{int(k):s(w0&(fl==k)) for k in np.unique(fl)[:8]})
Q=np.nanpercentile(nt,[0,20,40,60,80,100]); print('points',Q)
print('rows b/a <.5,.5-.6,.6-.7,.7-.8,>.8; columns number of brightness points (fifths)')
for a_,b_ in ((0,.5),(.5,.6),(.6,.7),(.7,.8),(.8,1.1)): print('  %.1f-%.1f '%(a_,b_),' '.join(s(w0&(ba>=a_)&(ba<b_)&(nt>=Q[k])&(nt<=Q[k+1])) for k in range(5)))
for a_,b_ in ((0,30),(30,40),(40,50),(50,65),(65,300)): print('  points %3d-%3d'%(a_,b_),s(w0&(nt>=a_)&(nt<b_)),'elongated <.65:',s(w0&(nt>=a_)&(nt<b_)&(ba<.65)),'and |x|>.6',s(w0&(nt>=a_)&(nt<b_)&(ba<.65)&(abs(x_)>.6)))
Hq=np.nanpercentile(H_,[0,33,67,100]); print('by brightness H thirds, elongated and many points / few points:'); m=np.nanmedian(nt)
for k in range(3): w=w0&(H_>=Hq[k])&(H_<=Hq[k+1])&(ba<.65); print('   H %.1f-%.1f'%(Hq[k],Hq[k+1]),s(w&(nt>=m)),'|',s(w&(nt<m)))
print('period h <4,4-8,8-20,20-100,>100:',' '.join(s(w0&(per>=a_)&(per<b_)) for a_,b_ in ((0,4),(4,8),(8,20),(20,100),(100,1e5)))); print('families:'); 
for f in sorted(set(L[:,1]),key=lambda f:-(L[:,1]==f).sum())[:14]: w=w0&(L[:,1]==f); print('   %4d a %.2f all %s | forward %s | backward %s'%(f,np.median(ap[w]),s(w),s(w&(g>0)),s(w&(g<0))))
