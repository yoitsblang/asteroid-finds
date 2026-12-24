"""pscan.py PART OF LISTFILE OUT: circular orbits, 0.3 to 700 d, radius within what a moon can do (x1.5)"""
from circ import *
import time,os
part,of=int(sys.argv[1]),int(sys.argv[2]); W=json.load(open(sys.argv[3])); W=set(W[part::of]); t0=time.time(); out={}; fn='%s_%d.json'%(sys.argv[4],part)
for f in sorted(glob.glob('rows/*.npy')):
    R=np.load(f); n=R[:,0].astype(int); h=[k for k in np.unique(n) if int(k) in W and str(k) not in out]
    for k in h:
        k=int(k); r=R[n==k]; D=dia(k); Q,y,V,s=base(r,D); t=r[:,1]-r[:,1].mean(); T=np.ptp(t); F=np.arange(1/700,1/.3,1/(3*T)); o,b=cscan(t,Q,y,V,F,E1,E2); L=[]; oo=o.copy(); c0=(y**2).sum()
        for _ in range(40):
            j=oo.argmax(); oo[max(0,j-3):j+4]=0; d,ff,pn,rad,er,res=cfit(t,Q,y,V,F[j],PN[b[j]]); P=1/ff
            if P>0: L.append((round(d,1),P,round(rad,3),round(er,3),round(rad/greatest(D,P),2),[round(float(x),3) for x in pn]))
        L.sort(key=lambda z:-z[0]); seen=[]
        for z in L:
            if all(abs(1/z[1]-1/q[1])*T>.7 for q in seen): seen.append(z)
        out[str(k)]=dict(D=D,G=r[0,17],N=len(r),c0=c0,L=[z for z in seen if z[4]<1.5][:6],best=seen[0][:5]); json.dump(out,open(fn,'w'))
print('DONE',len(out),'%.0f s'%(time.time()-t0))
