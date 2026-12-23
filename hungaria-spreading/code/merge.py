"""comb.npy with the rows of the careful second fit put in -> combm.npy (27 columns), combm_x.npy (dropped Gaia transits, largest one)"""
import numpy as np,glob
T=np.load('comb.npy'); ix={int(n):i for i,n in enumerate(T[:,0])}; X=np.zeros((len(T),3)); k=0
for f in sorted(glob.glob('comb2/*.npy')):
    for r in np.load(f):
        i=ix.get(int(r[0]))
        if i is None: continue
        X[i]=[1,*np.nan_to_num(r[27:29],nan=-1)]; k+=1; T[i,3:27]=r[3:27]
np.save('combm.npy',T); np.save('combm_x.npy',X); print(len(T),'asteroids,',k,'fitted twice,',int((X[:,1]>0).sum()),'of them with a wrong Gaia transit dropped,',int((X[:,1]<0).sum()),'failed')
