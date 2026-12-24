import sys; sys.path.insert(0,'F:/Lopside/referee2'); from fold import clean; from drops import trap,wrap; import numpy as np
for s in (90,91):
    R,y,e,r,ph,*_=clean(1365,s,nh=12,bin_h=1/6.); f=10**(-.4*y); ef=f*np.hypot(e,.003); 
    for nh in (4,6):
        A0=np.column_stack([np.ones(len(ph))]+[g(2*np.pi*j*ph) for j in range(1,nh+1) for g in(np.cos,np.sin)]); best=[]
        for c in np.arange(0,1,.01):
            A=np.column_stack([A0,-A0[:,0]*trap(wrap(ph-c),.047,.006)])/ef[:,None]; q,*_=np.linalg.lstsq(A,f/ef,rcond=None); rr=A@q-f/ef; C=np.linalg.inv(A.T@A)*max(1,(rr@rr)/len(f)); best.append((q[-1],C[-1,-1]**.5,c))
        b=np.array(best); near=(abs(wrap(b[:,2]-.21))<.06)|(abs(wrap(b[:,2]-.74))<.06); print(s,'harm',nh,'drop depth near the two minima: max %.4f +- %.4f at %.2f; whole turn largest |depth| %.4f'%(*b[near][b[near][:,0].argmax()],abs(b[:,0]).max()))
