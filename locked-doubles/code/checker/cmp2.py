"""his light function against mine at his best parameters"""
import re,numpy as np,numba as nb,pickle,shape3
src=open('F:/Lopside/tess/two.py',encoding='utf8').read(); a=src.index("@nb.njit"); b=src.index("def fold"); exec(src[a:b])
for f in ('16941_21_1_3','6916_58_1_1'):
    Z=pickle.load(open(f'F:/Lopside/tess/two_{f}.pkl','rb')); d=Z['d']; k,a,e,sh,tl=Z['best'][0][1:]; ph=2*np.pi*(np.arange(200)+.5)/200; L,X,Y=lc2(ph,d['Se'],d['Oe'],k,a,e,60,True); P=shape3.pair(k,a,e,e,1,1); M,X2,Y2=shape3.lc(ph,d['Oe'],d['Se'],*P,60,.1); print(f,'k %.2f a %.2f e %.2f'%(k,a,e),'largest difference of the two light curves %.4f of the light; light centre difference %.4f R'%(np.abs(L/L.mean()-M/M.mean()).max(),np.abs(X-X2).max()),'mean light centre x %.3f mine %.3f'%(X.mean(),X2.mean()))
    F=np.array(d['F']); print('   lowest %.2f; half width of the dips below the shoulder'%np.nanmin(F))
