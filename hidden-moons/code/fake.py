from circ import *
import time
part=int(sys.argv[1]); m=int(sys.argv[2]); rng=np.random.default_rng(100+part); o=np.load('jit.npy'); n=o[:,0].astype(int); c=o[:,2]/(o[:,1]-7); w=(o[:,5]>1.7)&(o[:,5]<4.2)&(o[:,3]<20)&(o[:,3]>2.5)&(o[:,4]<18.2)&(c<1.15)&(o[:,1]>30); W=set(rng.choice(n[w],m,replace=False).tolist()); out=[]; t0=time.time(); X={}
for f in sorted(glob.glob('rows/*.npy')):
    R=np.load(f); nn=R[:,0].astype(int)
    for k in np.unique(nn):
        if int(k) in W and int(k) not in X: X[int(k)]=R[nn==k]
for k,r in X.items():
    D=dia(k); Q,y,V,s=base(r,D); t=r[:,1]-r[:,1].mean(); T=np.ptp(t); P=np.exp(rng.uniform(np.log(.6),np.log(60))); u=rng.uniform(.25,1.); ec=0. if rng.random()<.67 else .3; p=rng.integers(400); ph=rng.uniform(0,6.283); mm=2*np.pi*t/P+ph; E=mm.copy()
    for _ in range(30): E=mm+ec*np.sin(E)
    aa=u*greatest(D,P); w0=rng.uniform(0,6.283); a1=E1[p]*np.cos(w0)+E2[p]*np.sin(w0); a2=-E1[p]*np.sin(w0)+E2[p]*np.cos(w0); sg=aa*((V@a1)*(np.cos(E)-ec)+(V@a2)*np.sin(E)*np.sqrt(1-ec*ec)); z=y+sg; z=z-Q@(Q.T@z); c0=(z**2).sum(); F=np.arange(1/700,1/.3,1/(3*T)); q,b=cscan(t,Q,z,V,F,E1,E2); L=[]; oo=q.copy()
    for _ in range(30):
        j=oo.argmax(); oo[max(0,j-3):j+4]=0; d,ff,pn,rad,er,res=cfit(t,Q,z,V,F[j],PN[b[j]]); 
        if ff>0: L.append((d,1/ff,rad,rad/greatest(D,1/ff),pn))
    L.sort(key=lambda x:-x[0]); S=[]
    for x in L:
        if x[3]<1.5 and all(abs(1/x[1]-1/h[1])*T>.7 for h in S): S.append(x)
    if len(S)<1: continue
    if len(S)<2: S.append((c0*0,1.,0,0,0))
    left=(c0-S[0][0])/(len(y)-12); gap=(S[0][0]-S[1][0])/max(left,1); nt=np.cross(E1[p],E2[p]); out.append((k,len(y),c0/(len(y)-7),P,u,ec,S[0][1],left,gap,S[0][2]/aa,float(nt@S[0][4]),abs(1/S[0][1]-1/P)*T)); np.save('fake_%d.npy'%part,np.array(out))
print('DONE',len(out),time.time()-t0)
