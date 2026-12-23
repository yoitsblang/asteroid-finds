"""Test A with all its controls. afam.py [open]. Without 'open' every K is printed only as error sizes."""
import numpy as np,sys; from test import *; OPEN='open' in sys.argv; rng=np.random.default_rng(11)
q0=abs(M[:,6])<=1; ok=(abs(x)<=1)&inb; Y=np.array([X[int(n)] for n in T[:,0]]); ex,ix=Y[:,3],Y[:,4]
def show(nm,v,s,m,w,**k): K,e,n,f=fit(v,s,m,w,300,rng,**k); print('  %-44s %6d  error %.2fe-4'%(nm,n,e*1e4)+(' | K = %+.2f e-4 (%+.1f errors)'%(K*1e4,K/e) if OPEN else '')); return K,e
print('main'); G={k:show(k,T[:,SRC[k]],T[:,SRC[k]+1],shape,ok) for k in ('ground','all','gaia','old','new','rubin','radial','normal')}; v,s=T[:,12],T[:,13]; g=1/D*np.sqrt(2.5/a)
print('control 2: place in e and sin i instead of a'); 
for nm,y in (('eccentricity',ex),('sin i',ix)):
    z=np.zeros(len(T))
    for f in big: k=(M[:,1]==f)&q0; j=3 if nm[0]=='e' else 4; w=fam==f; z[w]=np.clip((y[w]-np.median(M[k,j]))/(1.7*np.std(M[k,j])),-1,1)
    show(nm,v,s,z*g,ok)
sh=[]; 
for _ in range(100):
    m=shape.copy(); q=np.lexsort((H+rng.normal(0,.1,len(H)),fam)); q=q[ok[q]]; k=rng.integers(1,15,len(q))*rng.choice([-1,1],len(q)); j=np.clip(np.arange(len(q))+k,0,len(q)-1); y=np.where(fam[q[j]]==fam[q],x[q[j]],rng.permutation(x[q])); m[q]=y*g[q]; sh.append(fit(v,s,m,ok)[0])
print('control 1: shuffled places: mean %+.2f scatter %.2f errors'%(np.mean(sh)/G['ground'][1],np.std(sh)/G['ground'][1]))
# control 3: asteroids in no family, given the place formula of the family whose centre is nearest in e and sin i
P={}
for l in open('fam/proper_catalog24.tab',errors='replace'):
    c=l.split()
    try: P[int(c[10])]=(float(c[0]),float(c[2]),float(c[4]),float(c[8]))
    except Exception: pass
FM=set(np.load('members_first.npy')[:,0].astype(int)); import glob
for f in glob.glob('fam/families_2015/*.tab'):
    for l in open(f,errors='replace'):
        c=l.split(); 
        if c and c[0].isdigit(): FM.add(int(c[0]))
TT=np.load('combm.npy'); B_=np.array([(r[0],*P[int(r[0])],r[12],r[13]) for r in TT if int(r[0]) not in FM and int(r[0]) in P and np.isfinite(r[12])]); print('control 3: asteroids in no family',len(B_)); bestf=np.full(len(B_),-1); bd=np.full(len(B_),9e9); xx=np.zeros(len(B_)); 
for f in big:
    k=(M[:,1]==f)&q0; A=np.c_[np.ones(k.sum()),M[k,6]*10**(M[k,5]/5)]; (ac,c0),*_=np.linalg.lstsq(A,M[k,2],rcond=None); y=(B_[:,1]-ac)*10**(-B_[:,4]/5)/c0; d=np.hypot((B_[:,2]-np.median(M[k,3]))/.05,(B_[:,3]-np.median(M[k,4]))/.04); w=(abs(y)<=1)&(d<bd); bestf[w]=f; bd[w]=d[w]; xx[w]=y[w]
import test as TQ
w=(bestf>0)&(bd<3); pB=np.array([pv.get(f,.15) if np.isfinite(pv.get(f,np.nan)) else .15 for f in bestf]); DB=1329/np.sqrt(pB)*10**(-B_[:,4]/5); H_keep=TQ.H; TQ.H=B_[:,4]; K,e,n,f=fit(B_[:,5],B_[:,6],xx/DB*np.sqrt(2.5/B_[:,1]),w,300,rng,fa=bestf); TQ.H=H_keep; print('  false families %d  error %.2fe-4'%(n,e*1e4)+(' | K = %+.2f e-4 (%+.1f errors)'%(K*1e4,K/e) if OPEN else ''))
if OPEN:
    print('profile: mean of v*D (family constant and brightness trend removed), by place'); f_=np.isfinite(v)&(abs(v/s)<5)&ok; W=1/s[f_]**2; V=proj(v[f_],W,fam[f_],H[f_]); gg,xa=g[f_],x[f_]
    for l in np.arange(-1,1,.25): q=(xa>=l)&(xa<l+.25); ww=W[q]*gg[q]**2; print('   x %+.2f to %+.2f: %+.2f +- %.2f e-4 (%d)'%(l,l+.25,(W[q]*gg[q]*V[q]).sum()/ww.sum()*1e4,1e4/np.sqrt(ww.sum()),q.sum()))
    print('single families (K, errors):'); L=[]
    for f in sorted(big): w=ok&(fam==f); K,e,n,_=fit(v,s,shape,w); L.append((K/e,f,K,e,n))
    for z,f,K,e,n in sorted(L,key=lambda q:q[3])[:14]: print('   %3d %6d  %+.2f +- %.2f'%(f,n,K*1e4,e*1e4))
    zz=np.array([(q[2]-G['ground'][0])/q[3] for q in L]); print('   scatter of the families about the common K: chi2 %.1f for %d'%((zz**2).sum(),len(zz)-1))
