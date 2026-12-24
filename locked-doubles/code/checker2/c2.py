import sys; sys.path.insert(0,'F:/Lopside/referee2'); from data import *; import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from drops import go,model
q=tess(6674,91,2,db=.0125); np.save('d_6674.npy',q); print('bins',len(q),'err',np.median(q[:,2]))
P=36.565; fig,ax=plt.subplots(2,1,figsize=(17,11))
for a,bh in zip(ax,(1/3,)):
    R,y,e,r,ph,fr,Ra,m,tr,k=clean(6674,91,nh=14,bin_h=bh,clip=4); T=R[:,0]; h=T<2460785; a.plot(np.r_[ph[h],ph[h]+1],np.r_[y[h],y[h]],'b.'); a.plot(np.r_[ph[~h],ph[~h]+1],np.r_[y[~h],y[~h]],'r.'); a.set_ylim(1.3,-.6); a.grid(alpha=.4); a.set_xticks(np.arange(0,2.01,.05)); print('kept %.3f rms %.4f'%(fr,r.std())); T0=Ra[:,0]-2460000; bad=~k; print('clipped points (t, phase, mag resid, sky, bg peak):',[(round(t,2),round(t*24/P%1,2),round(float(v),2)) for t,v in zip(T0[bad],(m-tr)[bad])])
    f=10**(-.4*y); ef=f*np.hypot(e,.01)*.92; b=np.histogram(ph,40,weights=f)[0]/np.maximum(np.histogram(ph,40)[0],1); i=(np.arange(40)+.5)[np.argmin(b)]/40; x0=sorted([i,(i+.5)%1])
    for lab,g in (('all',h|True),('first part',h),('second part',~h)):
        Q,dQ,s=go(ph[g],f[g],ef[g],3 if lab!='all' else 4,x0); print(f'{lab}: centres {Q[0]:.4f}+-{dQ[0]:.4f} {Q[4]:.4f}+-{dQ[4]:.4f} half width {Q[1]:.4f}+-{dQ[1]:.4f} {Q[5]:.4f}+-{dQ[5]:.4f} depth {Q[3]:.3f}+-{dQ[3]:.3f} {Q[7]:.3f}+-{dQ[7]:.3f} scale {s:.2f}')
# aperture comparison near phase .08 first part
for ap in (0,1,2,4):
    R,y,e,r,ph,*_=clean(6674,91,ap=ap,nh=14); h=R[:,0]<2460785; print('ap',ap,'first part phase .04-.12:',[(round(p,3),round(v,2),round(cx,2),round(cy,2),round(bb)) for p,v,cx,cy,bb in zip(ph[h],y[h],R[h,11],R[h,12],R[h,13]) if .04<p<.12][:14])
plt.savefig('F:/Lopside/referee2/p6.png',dpi=60)
