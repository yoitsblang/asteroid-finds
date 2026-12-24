from ref import *
import time
d={}
for q in ('ps1_0','ps2_0','ps2_1'): d.update(json.load(open('F:/Moons/%s.json'%q)))
part=int(sys.argv[1]); ks=np.random.default_rng(11).permutation(sorted(int(k) for k in d))[part*220:(part+1)*220]; t0=time.time(); R=load(ks.tolist()); print('loaded',len(R),'of',len(d),'%.0f s'%(time.time()-t0)); o=[]; rl=[]
for n in ks:
    n=int(n)
    if n not in R or time.time()-t0>100: continue
    r=R[n]; g=visits(r); D,U,y,V,t=prep(r,'his'); T=np.ptp(t); F=np.arange(1/700,1/.3,1/(3*T)); rng=np.random.default_rng(n)
    z=shuffle(y,g,rng); z=z-U@(U.T@z); c0=z@z; _,oc,jp=scan(U,z,V,t,F,ell=False); S=peaks(U,z,V,t,D,F,oc,jp,T,m=6)
    if len(S)<2: o.append((n,c0/(len(y)-7),-1,9,0,len(y))); continue
    left=(c0-S[0][0])/(len(y)-12); o.append((n,c0/(len(y)-7),(S[0][0]-S[1][0])/max(left,1),left,S[0][1],len(y)))
o=np.array(o); np.save('shuf_%d.npy'%part,o); real=[(lambda L,left:(L[0][0]-L[1][0])/max(left,1) if len(L)>1 else -1)(d[str(int(n))]['L'],(d[str(int(n))]['c0']-(d[str(int(n))]['L'][0][0] if d[str(int(n))]['L'] else 0))/(d[str(int(n))]['N']-12)) for n in o[:,0]]
real=np.array(real); print(len(o),'shuffled: gap>12: %d, >8: %d, >6: %d, max %.1f | gap>12 and left<1.5: %d | same objects real: gap>12 %d, >6 %d | %.0f s'%((o[:,2]>12).sum(),(o[:,2]>8).sum(),(o[:,2]>6).sum(),o[:,2].max(),((o[:,2]>12)&(o[:,3]<1.5)).sum(),(real>12).sum(),(real>6).sum(),time.time()-t0)); print(np.round(o[o[:,2]>8],2))
