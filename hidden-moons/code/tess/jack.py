"""each passage by itself, and the rank again without the deepest passage"""
import sys; sys.argv=['x']
import json,pickle,glob,os,numpy as np
from ecl import prep,despin,LC,sp
F={z['number']:z for z in json.load(open('F:/Moons/final.json'))}; C=json.load(open('tilt.json'))
for k in ('4350_91_1_3','699_44_4_2','6364_46_3_4','6364_46_4_1','27789_87_1_3','27789_54_1_4','16394_18_1_2','3930_*','2786_48_1_4','6905_13_1_2'):
  for f in glob.glob('lc/'+k+'.pkl'):
    kk=os.path.basename(f)[:-4]; n=int(kk.split('_')[0]); z=F[n]; q=prep(pickle.load(open(f,'rb')))
    if q is None: continue
    t,y,w=q; T=np.ptp(t); h=None
    try: h=float(LC[n]['P'])
    except Exception: h=sp.get(n)
    c,fb,e,x=despin(t,y,w,24/h+np.linspace(-1.5/T,1.5/T,31),step=2.) if h and h<16 else despin(t,y,w,[1.],nh=0,step=2.)
    s2=np.median((e*np.sqrt(w))**2)/.4549; w=w/s2; g=abs(e)*np.sqrt(w)<4.5; t,e,w=t[g],e[g],w[g]; dur=z['D']/(2*np.pi*z['a']/z['P'])
    def one(P,det=False,skip=None):
        m=max(6,int(np.ceil(3*P/dur))); m+=m%2; ww=w
        if skip is not None: ww=np.where(abs(t-skip)<dur*.6,0,w)
        b=np.minimum(((t/P)%1*m).astype(int),m-1); A,B=np.bincount(b,ww*e,m),np.bincount(b,ww,m); A,B=A+np.roll(A,1)+np.roll(A,-1),B+np.roll(B,1)+np.roll(B,-1); A2,B2=A+np.roll(A,m//2),B+np.roll(B,m//2); full=(B>0)&(np.roll(B,m//2)>0); o=np.where(full,-A2/np.sqrt(np.maximum(B2,1e-9)),-9); j=o.argmax(); return (o[j],P,(j+.5)/m) if det else o[j]
    two=lambda P,skip=None,det=False: max((one(P*(1+u*P/T),det,skip) for u in np.linspace(-.15,.15,7)),key=lambda r:r[0] if det else r)
    o,P,ph=two(z['P'],det=True); ev=[]
    for c_ in np.arange(np.floor(t[0]/P*2)-1,np.ceil(t[-1]/P*2)+1):
        x0=(c_/2+ph)*P; i=abs(t-x0)<dur/2
        if w[i].sum()>0 and i.sum()>=3: d=-(w[i]*e[i]).sum()/w[i].sum(); s=1/np.sqrt(w[i].sum()); ev.append((x0,d,s))
    ev=np.array(ev); worst=ev[(ev[:,1]/ev[:,2]).argmax(),0]; rng=np.random.default_rng(2); PR=[p for p in z['P']*rng.uniform(.6,1.6,900) if abs(1/p-1/z['P'])>1.5/T][:400]
    o2=two(z['P'],skip=worst); R=np.array([two(p,skip=worst) for p in PR]); R1=np.array([two(p) for p in PR]); print('%-13s %.1f sigma rank %d; without the deepest passage %.1f sigma rank %d; passages: %s'%(kk,o,1+(R1>=o).sum(),o2,1+(R>=o2).sum(),' '.join('%.1f(%.1f)'%(100*d,s*100) for x0,d,s in ev)))
