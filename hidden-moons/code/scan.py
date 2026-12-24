"""scan.py PART OF: all asteroids whose jitter leaves room for a wobble; best periods 0.5 to 400 d; the same after mixing the residuals 6 times"""
from search import *
import time
part,of=int(sys.argv[1]),int(sys.argv[2]); t0=time.time(); rng=np.random.default_rng(part); out=[]; st=np.load('stat.npy'); ex=st[:,2]-(st[:,1]-7); want=set(st[(ex>45)&(st[:,1]>=25)][:,0].astype(int).tolist()); want=set(sorted(want)[part::of]); print(len(want),'to scan',flush=True); c=0
for f in sorted(glob.glob('rows/*.npy')):
    R=np.load(f); n=R[:,0].astype(int); b=np.nonzero(np.r_[True,n[1:]!=n[:-1]])[0]; e=np.r_[b[1:],len(R)]
    for i,j in zip(b,e):
        if int(R[i,0]) not in want: continue
        want.discard(int(R[i,0])); r=R[i:j]; k=int(r[0,0]); D=dia(k); F,o,(Q,y,V,s,t)=search(r,D,pmin=.5,over=3); chi0=(y**2).sum(); J=o.argmax(); oo=o.copy(); alt=[]
        for _ in range(4): q=oo.argmax(); alt+=[1/F[q],oo[q]]; oo[max(0,q-5):q+6]=0
        x,res,cov=solve(t,Q,y,V,F[J]); amp=np.sqrt((x**2).sum()/2); mx=[]
        for _ in range(6): z=y[rng.permutation(len(y))]*1.; z=z-Q@(Q.T@z); z*=np.sqrt(chi0/(z**2).sum()); mx.append(scan(t,Q,z,V,F[0],F[1]-F[0],len(F)).max())
        top=np.sort(y**2)[::-1]; out.append([k,D,len(r),r[0,17],r[0,18],chi0,o[J],1/F[J],amp,(res**2).sum(),np.mean(mx),np.max(mx),top[0],top[1],np.median(s),np.median(r[:,4]),(o>o[J]-12).sum(),*alt[2:],*x]); c+=1
        if c%200==0: print(c,'%.0f s'%(time.time()-t0),flush=True); np.save('scan_%d.npy'%part,np.array(out))
np.save('scan_%d.npy'%part,np.array(out)); print('DONE',c,'%.0f s'%(time.time()-t0))
