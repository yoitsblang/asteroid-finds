"""Test D: can the known moon make the jitter? fit its circle at the published period (window for synodic), radius limited to 1.5 times what the pair can give; what is left"""
from circ import *
import bin as B
from blindp import PUB
R={}
for f in sorted(glob.glob('rows/*.npy')):
    X=np.load(f); n=X[:,0].astype(int)
    for k in PUB:
        if k not in R and (n==k).any(): R[k]=X[n==k]
d=json.load(open('ps1_0.json')); o=np.load('jit.npy'); 
def circle(t,Q,y,V,f0,hw):
    T=np.ptp(t); F=f0+np.arange(-hw,hw,1/(4*T)); q,b=cscan(t,Q,y,V,F,E1,E2); j=q.argmax(); return cfit(t,Q,y,V,F[j],PN[b[j]])
for k,P in PUB.items():
    r=R[k]; D=dia(k); Q,y,V,s=base(r,D); t=r[:,1]-r[:,1].mean(); c0=(y**2).sum(); dof=len(y)-7; g=greatest(D,P); fl=lambda n,R_: None
    # largest possible mean square from the known moon: average over poles at radius 1.2*g, orbit terms taken out
    m=[]
    for p in range(0,400,8):
        for ph in (0,1.5): X=g*1.2*((V@E1[p])*np.cos(2*np.pi*t/P+ph)+(V@E2[p])*np.sin(2*np.pi*t/P+ph)); X=X-Q@(Q.T@X); m.append((X**2).sum())
    dr,f,pn,rad,er,res=circle(t,Q,y,V,1/P,.0012+.003/P); L=d[str(k)]['L'] if str(k) in d else None; out='%6d D %.1f P known %.3f: excess of chi2 %.0f, most a moon there can make (any pole) %.0f, mean %.0f | circle at known P takes %.0f with R %.2f (greatest %.2f)'%(k,D,P,c0-dof,max(m),np.mean(m),dr,rad,g)
    if L: 
        b=L[0]; y2=y-0; dd,ff,pp,ra,ee,re=circle(t,Q,y,V,1/b[1],.0003); d2,f2,p2,r2,e2,re2=circle(t,Q,re-Q@(Q.T@re),V,1/P,.0012+.003/P); out+=' | mine %.3f takes %.0f, R %.2f; then the known one takes %.0f more (R %.2f+-%.2f), left %.2f'%(b[1],dd,ra,d2,r2,e2*r2,((re2**2).sum())/(len(y)-17))
    print(out,flush=True)
