import numpy as np,sys; import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
L=[(1313,13,25.484),(9607,44,82.012),(15321,92,18.197),(15321,37,18.206),(27483,21,33.275),(34873,90,41.794),(34873,56,41.773),(35618,47,20.196),(11511,61,22.195)]; fig,ax=plt.subplots(5,2,figsize=(18,24)); ax=ax.ravel()
for a,(n,s,P) in zip(ax,L):
    q=np.load(f'F:/Lopside/referee3/d_{n}.npy'); q=q[q[:,10]==s]; p=((q[:,0]-2460000)*24/P)%1
    for g in np.unique(q[:,11]): k=q[:,11]==g; i=np.argsort(p[k]); a.errorbar(p[k][i],10**(-.4*q[k,1][i]),q[k,2][i]*.92*10**(-.4*q[k,1][i]),fmt='o-',ms=2.5,lw=.6)
    a.set_title(f'{n} s{s}'); a.grid(alpha=.4); a.set_xticks(np.arange(0,1.01,.05))
plt.tight_layout(); plt.savefig('F:/Lopside/referee3/folds.png',dpi=50)
