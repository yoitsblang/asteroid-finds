import sys; sys.path.insert(0,'F:/Lopside/referee2'); from geom import *; from fold import *; import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
p=pole(92,-62); fig,ax=plt.subplots(3,1,figsize=(16,15))
for a,s in zip(ax,(68,49,45)):
    R,y,e,r,ph,fr,*_=clean(49938,s,nh=8 if s==45 else 12); i=[0,len(R)//2,-1]; Bo,Lo=ang(p,R[:,5:8]); Bs,Ls=ang(p,R[:,8:11]); print(s,'n',len(y),'kept %.3f'%fr,'rms %.3f'%r.std(),'B_obs',Bo[i].round(1),'B_sun',Bs[i].round(1),'dlon',((Ls-Lo+180)%360-180)[i].round(1),'phase',R[i,4].round(1))
    b=np.floor(ph*60).astype(int); xm=(np.arange(60)+.5)/60; md=np.array([np.median(y[b==j]) for j in range(60)]); a.plot(np.r_[ph,ph+1],np.r_[y,y],'.',c='.6',ms=4); a.plot(np.r_[xm,xm+1],np.r_[md,md],'ro-',ms=4); a.set_ylim(1.4 if s!=45 else 2.5,-.7); a.grid(alpha=.4); a.set_title(f'49938 s{s}')
plt.tight_layout(); plt.savefig('F:/Lopside/referee2/p4.png',dpi=60)
z=np.load('F:/Lopside/referee2/z_49938.npz'); B=ang(p,z['E'])[0]; B2=ang(p,z['S'])[0]
yr=(z['t']-2451545)/365.25+2000; o=np.argsort(yr); g=np.r_[0,np.where(np.diff(yr[o])>.3)[0]+1,len(o)]
for q in range(len(g)-1): k=o[g[q]:g[q+1]]; print('ztf 49938 %.2f-%.2f'%(yr[k[0]],yr[k[-1]]),'n',len(k),'B_obs %.0f..%.0f'%(B[k].min(),B[k].max()),'B_sun %.0f..%.0f'%(B2[k].min(),B2[k].max()))
z=np.load('F:/Lopside/referee2/z_1365.npz'); yr=(z['t']-2451545)/365.25+2000; o=np.argsort(yr); g=np.r_[0,np.where(np.diff(yr[o])>.3)[0]+1,len(o)]
for q in range(len(g)-1):
    k=o[g[q]:g[q+1]]; t=''
    for P in ((325,58),(152,48)): t+=' B_obs %.0f..%.0f B_sun %.0f..%.0f |'%(*np.percentile(ang(pole(*P),z['E'][k])[0],[0,100]),*np.percentile(ang(pole(*P),z['S'][k])[0],[0,100]))
    print('ztf 1365 %.2f-%.2f'%(yr[k[0]],yr[k[-1]]),'n',len(k),t)
