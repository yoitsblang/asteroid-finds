"""fast rows against the full engine for the same asteroids"""
from mrows import *
import time
R=np.concatenate([np.load(f) for f in glob.glob('F:/Rulers/rows/a*.npy')]); g=files()[0]; a=np.load(g); t=np.load(g.replace('.npy','_t.npy')); o=np.lexsort((a[:,1],a[:,0])); a,t=a[o],t[o]; c=0; T=time.time()
def f(z,s):
    A=z[:,8:15]/s[:,None]; A=A/np.sqrt((A**2).sum(0)); y=z[:,7]/s; return y-A@np.linalg.lstsq(A,y,rcond=None)[0]
for n in np.unique(a[:,0]).astype(int):
    q0=R[R[:,0]==n]
    if len(q0)<20: continue
    w=a[:,0]==n; q=rows(n,a[w],t[w])
    if q is None or len(q)!=len(q0): print(n,'passages',None if q is None else len(q),len(q0)); continue
    s=np.sqrt(q0[:,2]+q0[:,3]+.03); e,e0=f(q,s),f(q0,s); print(n,len(q),'chi2 fast %.1f full %.1f, corr %.4f, rms difference %.3f sigma, S-term corr %.5f'%((e**2).sum(),(e0**2).sum(),np.corrcoef(e,e0)[0,1],np.sqrt(((e-e0)**2).mean()),np.corrcoef(q[:,14],q0[:,14])[0,1])); c+=1
    if c>14: break
print('%.2f s'%(time.time()-T))
