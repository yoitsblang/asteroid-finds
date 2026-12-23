import sys; sys.path.insert(0,'F:/AsteroidPairs/comet'); from decam import *; import pickle
fn,ra,dec,out=sys.argv[1],float(sys.argv[2]),float(sys.argv[3]),sys.argv[4]
z=find(fn,ra,dec)
if z is None: print('not on any chip'); sys.exit()
H0,H,A,X,Y,M=z; print(H0.get('DATE-OBS'),H0.get('FILTER'),H0.get('EXPTIME'),'seeing',H0.get('DIMMSEE'),H.get('FWHM'),H.get('SEEING'),H0.get('MAGZERO'),H0.get('MAGZPT'),H.get('ZQUANTIZ'),H.get('ZCMPTYPE'))
i,j=int(round(Y)),int(round(X)); r=600; y0,x0=max(0,i-r),max(0,j-r); C=A[y0:i+r+1,x0:j+r+1]; np.savez(out,C=C,X=X-x0,Y=Y-y0,M=M,zp=H0.get('MAGZERO',np.nan),exp=H0.get('EXPTIME')); bg=np.nanmedian(C); sd=1.4826*np.nanmedian(abs(C-bg)); print('cutout',C.shape,'target at %.1f %.1f'%(X-x0,Y-y0),'sky %.1f noise %.2f'%(bg,sd),'scale %.3f'%(3600*np.sqrt(abs(np.linalg.det(M)))))
w=C[int(Y-y0)-12:int(Y-y0)+13,int(X-x0)-12:int(X-x0)+13]; k=np.unravel_index(np.nanargmax(w),w.shape); print('brightest near target: %.0f sigma at offset %d %d'%((w.max()-bg)/sd,k[1]-12,k[0]-12))
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from scipy.ndimage import gaussian_filter
s=(np.nan_to_num(C,nan=bg)-bg)/sd; a,b=int(round(Y-y0)),int(round(X-x0)); fig,ax=plt.subplots(1,2,figsize=(13,6.6)); ax[0].imshow(s[a-150:a+151,b-150:b+151],vmin=-2,vmax=8,cmap='gray',origin='lower'); ax[1].imshow(gaussian_filter(s,2)[a-60:a+61,b-60:b+61],vmin=-.4,vmax=1.6,cmap='gray',origin='lower')
E_=np.linalg.solve(M,[1,0]); N_=np.linalg.solve(M,[0,1]); E_/=np.hypot(*E_); N_/=np.hypot(*N_)
for v,c in ((E_,'E'),(N_,'N')): ax[1].plot([20,20+12*v[0]],[100,100+12*v[1]],'y'); ax[1].text(20+15*v[0],100+15*v[1],c,color='y')
ax[0].set_title('2024-08-26 DECam, 80" wide'); ax[1].set_title('zoom 32", smoothed'); plt.tight_layout(); plt.savefig(out+'.png',dpi=80)
