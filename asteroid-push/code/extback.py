"""Table of the 1,005 big asteroids carried back to 1993 (from pert_eph2.npy, 2014.3 to 2026.9). Output F:/Yark/pert_long.npy, first time JD TR-4500*2"""
import os,sys; sys.path[:0]=['F:/Masses']; os.chdir('F:/Masses')
import numpy as np,time; sys.path.insert(0,'F:/Yark'); from lmodel import *; H0=np.load('pert_eph2.npy'); n=H0.shape[2]; K1=4500; add=K1-590; i0=10; k0=i0-590; X=H0[i0,:3].T.copy(); V=H0[i0,3:6].T.copy(); gm=PGM0*KM; h=-HS; P=np.zeros((11,3)); W=np.zeros((11,3)); H=np.zeros((len(H0)+add,9,n)); H[add:]=H0; chk=0; t0=time.time()
for k in range(k0,-K1-1,-1):
    t=TR+k*HS; KX=np.zeros((12,n,3)); KV=np.zeros((12,n,3))
    for s in range(12): x=X+h*np.tensordot(RA[s,:s],KX[:s],1) if s else X.copy(); v=V+h*np.tensordot(RA[s,:s],KV[:s],1) if s else V.copy(); planets(t+RC[s]*h,CC,INIT,LEN,DEG,P,W); grav(x,v,t,gm,P,W,GMP,KV[s]); KX[s]=v
    i=k+K1
    if k>=-590: chk=max(chk,abs(H[i,:3]-X.T).max()*AU)
    H[i,:3]=X.T; H[i,3:6]=V.T; H[i,6:]=KV[0].T; X=X+h*np.tensordot(RB,KX,1); V=V+h*np.tensordot(RB,KV,1)
    if k%500==0: print(k,'%.0f s'%(time.time()-t0),flush=True)
print('overlap check km',chk,'starts JD',TR-K1*HS); np.save('F:/Yark/pert_long.npy',H)
