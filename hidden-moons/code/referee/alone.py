"""what is each new case worth alone: comb at the fixed period seen from the Earth, common phase over all curves of one season, stars out, wave out; null = the residuals in shuffled blocks of 0.35 d"""
from three import *
import time
t0=time.time(); rng=np.random.default_rng(6)
def prep(f,wave=False,Pa=None):
    n,t,y,N,B,L,e,s,h=load(f); bad=(N>1.5*np.median(N))|(B>3*np.median(B)); bt=t[bad]; near=np.zeros(len(t),bool)
    if len(bt): near=np.array([abs(bt-x).min()<.03 for x in t])
    g=~near&(abs(e)<5*s); t,e=t[g],e[g]
    if wave: c,sn=np.cos(4*np.pi*t/Pa),np.sin(4*np.pi*t/Pa); A=np.c_[np.ones(len(t)),c,sn]; e=e-A@np.linalg.lstsq(A,e,rcond=None)[0]
    return t,e/s,s
def comb(t,e,H,w,q):  # q: grid of phases in days
    m=len(q); S=np.zeros(m); n=np.zeros(m); ph=t%H; o=np.argsort(ph); p=np.r_[ph[o]-H,ph[o],ph[o]+H]; C=np.r_[0,np.cumsum(np.r_[e[o],e[o],e[o]])]; a=np.searchsorted(p,q-w/2); b=np.searchsorted(p,q+w/2); return C[b]-C[a],(b-a).astype(float)
def shuf(t,e):  # move blocks of residuals to other places, keep the times
    bl=np.floor((t-t[0])/.35).astype(int); u=rng.permutation(bl.max()+1); return np.concatenate([e[bl==k] for k in u if (bl==k).any()])
def test(name,fs,Pa,wave):
    n=int(fs[0].split('_')[0]); z=F[n]; w=z['D']/(2*np.pi*z['a']/z['P']); H=Pa/2; D=[prep(f,wave,Pa) for f in fs]; q=np.arange(0,H,w/8); sw=[1/x[2] for x in D]
    def st(E):
        S=0;W=0
        for (t,_,s),e,v in zip(D,E,sw): a,b=comb(t,e,H,w,q); S=S+a*v; W=W+b*v*v
        return -S/np.sqrt(np.maximum(W,1e-9)),S,W
    zz,S,W=st([x[1] for x in D]); j=zz.argmax(); nul=np.array([st([shuf(x[0],x[1]) for x in D])[0].max() for _ in range(1500)]); p=(1+(nul>=zz[j]).sum())/1501; x=(nul.mean(),nul.std()); 
    sides=[[],[]]; tot=[]
    for (t,e,s) in D:
        for k in np.arange(np.floor(t[0]/H)-1,np.ceil(t[-1]/H)+1):
            i=abs(t-k*H-q[j])<w/2; full=w/np.median(np.diff(t))
            if i.sum()>.5*full: d=e[i].mean()*s; sides[int(k)%2].append((d,s/np.sqrt(i.sum()))); tot.append((d,s/np.sqrt(i.sum())))
    A,B=[np.array(x) for x in sides]; tot=np.array(tot); wm=lambda x:((x[:,0]/x[:,1]**2).sum()/(1/x[:,1]**2).sum(),(1/x[:,1]**2).sum()**-.5) if len(x) else (np.nan,np.nan); jk=min(range(len(tot)),key=lambda i:tot[i,0]/tot[i,1]); rest=np.delete(tot,jk,0)
    print('%-26s wave out %d: %.1f sigma, shuffled %.1f+-%.1f (max %.1f), p = %.4f | depth A %.3f+-%.3f (%d), B %.3f+-%.3f (%d), all %.3f, without the deepest %.3f+-%.3f | passages below zero %d of %d, below half the mean depth %d'%(name,wave,zz[j],*x,nul.max(),p,*wm(A),len(A),*wm(B),len(B),wm(tot)[0],*wm(rest),(tot[:,0]<0).sum(),len(tot),(tot[:,0]<wm(tot)[0]/2).sum()),flush=True); return q[j],zz,q,D
a={}
for wave in (False,True):
    test('6364 s46 cam 3',['6364_46_3_4'],2.3055,wave); test('6364 s46 cam 4',['6364_46_4_1'],2.3055,wave); test('6364 s46 both',['6364_46_3_4','6364_46_4_1'],2.3055,wave)
    test('699 s44 ccd 2',['699_44_4_2'],2.0830,wave); test('699 s44 ccd 3',['699_44_4_3'],2.0830,wave); test('699 s44 both',['699_44_4_2','699_44_4_3'],2.0830,wave)
    test('27789 s87',['27789_87_1_3'],2.3954,wave); test('27789 s54',['27789_54_1_4'],2.3953,wave)
# camera 4 of 6364 at the phase fixed by camera 3
H=2.3055/2; w=F[6364]['D']/(2*np.pi*F[6364]['a']/F[6364]['P']); q=np.arange(0,H,w/8)
for f1,f2,H,n in (('6364_46_3_4','6364_46_4_1',2.3055/2,6364),('699_44_4_2','699_44_4_3',2.083/2,699)):
    w=F[n]['D']/(2*np.pi*F[n]['a']/F[n]['P']); q=np.arange(0,H,w/8); r=[]
    for f in (f1,f2): t,e,s=prep(f); S,W=comb(t,e,H,w,q); r.append(-S/np.sqrt(np.maximum(W,1e-9)))
    j=r[0].argmax(); print(f2,'at the phase fixed by',f1,': %.1f sigma; share of all phases as good %.3f; its own best %.1f sigma, %.3f d away; length %.1f d'%(r[1][j],(r[1]>=r[1][j]).mean(),r[1].max(),((q[r[1].argmax()]-q[j]+H/2)%H)-H/2,np.ptp(t)))
# other seasons of the same asteroids: deepest comb
for f,Pa in (('6364_17_1_4',2.304),('6364_67_1_4',2.304),('6364_86_1_4',2.304),('699_9_1_2',2.082),('699_62_1_2',2.082),('27789_70_2_1',2.395),('27789_70_3_2',2.395)):
    n=int(f.split('_')[0]); z=F[n]; w=z['D']/(2*np.pi*z['a']/z['P']); q=np.arange(0,Pa/2,w/8); t,e,s=prep(f); S,W=comb(t,e,Pa/2,w,q); d=np.where(W>5,S/np.maximum(W,1)*s,0); j=d.argmin(); print('  other season %-13s deepest comb %.3f+-%.3f'%(f,d[j],s/np.sqrt(W[j])))
print('%.0f s'%(time.time()-t0))
