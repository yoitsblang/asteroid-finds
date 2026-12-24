"""search down to 1 h (24/d): is the published period still best when the spin range is allowed? no radius limit"""
from ref import *
import time
t0=time.time(); sec=json.load(open('sec.json')); d={x['n']:x for q in('ps1','ps2') for x in json.load(open('F:/Moons/%s_cv.json'%q))}; st=int(sys.argv[1]); ks=sec[st:st+22]; R=load(ks)
for n in ks:
    if time.time()-t0>98: print('stopped before',n); break
    r=R[n]; D,U,y,V,t=prep(r,'his'); T=np.ptp(t); P=d[n]['P']; F1=np.arange(1/700,1/.3,1/(3*T)); F2=np.arange(1/.3,24.,1/(2.5*T)); _,o1,j1=scan(U,y,V,t,F1,ell=False); _,o2,j2=scan(U,y,V,t,F2,ell=False); c0=y@y
    def top(F,o,jp,m=3):
        b=(0,);oo=o.copy()
        for _ in range(m):
            j=oo.argmax(); oo[max(0,j-3):j+4]=0; z=refine(U,y,V,t,F[j],PO[jp[j]],T)
            if z[0]>b[0]: b=z
        return b
    a=top(F1,o1,j1); b=top(F2,o2,j2); left=(c0-a[0])/(len(y)-12); print('%6d claimed %.4f d | best over 0.3 d: %.4f d takes %.0f of %.0f | best under 0.3 d: %.5f h takes %.0f -> margin %.0f (in units of left: %.0f)%s'%(n,P,1/a[1],a[0],c0,24/b[1],b[0],a[0]-b[0],(a[0]-b[0])/max(left,1),'' if a[0]-b[0]>12*max(left,1) else '   <<< not over 12'),flush=True)
