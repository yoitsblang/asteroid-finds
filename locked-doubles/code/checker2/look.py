import numpy as np,sys,glob
for f in sorted(glob.glob('F:/Lopside/referee2/px_*.npz')):
    z=np.load(f); k=z['ins']&z['ok']; i=np.where(k)[0]; j=i[np.linspace(0,len(i)-1,12).astype(int)]; print(f[-22:],'dt %.1f s'%(z['dt']*86400)); print('  day',(z['jd'][j]-z['jd'][i[0]]).round(1)); print('  x',z['x'][j].round(0)); print('  y',z['y'][j].round(0)); print('  V',z['V'][j].round(2))
