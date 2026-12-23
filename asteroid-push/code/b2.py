"""Test B2: the same with the spin axes of Gaia DR4, agreement of the two tables, and elongated against rounder asteroids"""
import json
import spintest as SM; from spintest import *; import csv
rng=np.random.default_rng(7); A0=np.load('combm.npy'); _,i=np.unique(A0[:,0],return_index=True); A0=A0[i]; R={int(r[0]):r for r in list(csv.reader(open('dr4spin.csv')))[1:]}
U=A0[[int(n) in R for n in A0[:,0]]]; r=[R[int(n)] for n in U[:,0]]; fl=lambda x:float(x) if x else np.nan; per,lo,la,ba,Hx=[np.array([fl(q[k]) for q in r]) for k in (1,2,3,5,12)]
O=np.load('normal.npy'); on=dict(zip(O[:,0].astype(int),O[:,1:])); N_=np.array([on[int(n)] for n in U[:,0]]); e=np.radians(23.4392911); b,l=np.radians(la),np.radians(lo); x,y,z=np.cos(b)*np.cos(l),np.cos(b)*np.sin(l),np.sin(b); Ax=np.c_[x,y*np.cos(e)-z*np.sin(e),y*np.sin(e)+z*np.cos(e)]; c0=(Ax*N_[:,:3]).sum(1); cd=c0*np.sign(per)
B=json.load(open('bft.json'))['d'] if 'json' in globals() else __import__('json').load(open('bft.json'))['d']; dia=np.array([(B.get(str(int(n)),[None,None])[1] or np.nan) for n in U[:,0]]); alb=np.array([(B.get(str(int(n)),[None])[0] or np.nan) for n in U[:,0]]); a=U[:,1]; zn=np.digitize(a,[2.5,2.82]); hq=np.array([hd.get(int(n),g-3.3) for n,g in zip(U[:,0],U[:,2])]); D=np.where(np.isfinite(dia),dia,1329/np.sqrt(np.array([.2,.14,.09])[zn])*10**(-hq/5)); ok=(D<30)&(D>.3)&(a>2)&(a<3.5)&(N_[:,3]>1.67); G=1/D*np.sqrt(2.5/a)
SM.zone,SM.H=zn,U[:,2]; v,s=U[:,12],U[:,13]; sd=dict(zip(T[:,0].astype(int),co)); cs=np.array([sd.get(int(n),np.nan) for n in U[:,0]]); both=np.isfinite(cs)
print(len(U),'with a Gaia DR4 axis, pole latitude below 0 as listed:',(la<0).sum(),'| period negative:',(per<0).sum()); w=both&ok
print('sense agrees with the first table, using the sign of the period: %.1f%% of %d; without that sign: %.1f%%'%(100*(np.sign(cd[w])==np.sign(cs[w])).mean(),w.sum(),100*(np.sign(c0[w])==np.sign(cs[w])).mean()))
def p(nm,w,c=cd): K,er,n,f=fit(v,s,G*c,ok&w&np.isfinite(c),300,rng); print('  %-46s %6d  K2 = %+.2f +- %.2f e-4 (%.1f errors)'%(nm,n,K*1e4,er*1e4,K/er)); return K,er
al=np.ones(len(U),bool); ag=np.sign(cd)==np.sign(cs); p('Gaia DR4 axes, all',al); p('Gaia DR4 axes, asteroids not in the first test',~both); p('both tables agree on the sense',ag); p('tables disagree, Gaia axis taken',both&~ag); p('tables disagree, first table taken',both&~ag,cs)
print(' shape (b/a of Gaia DR4)'); 
for lo_,hi in ((0,.55),(.55,.7),(.7,.85),(.85,1.01)): p('b/a %.2f to %.2f'%(lo_,hi),(ba>=lo_)&(ba<hi))
p('elongated under 0.7, tables agree',(ba<.7)&ag); p('rounder over 0.7, tables agree',(ba>=.7)&ag); 
for lo_,hi in ((0,.55),(.55,.7),(.7,.85),(.85,1.01)): q=w&(ba>=lo_)&(ba<hi); print('   share of agreeing sense, b/a %.2f-%.2f: %.1f%% of %d; median size %.1f km'%(lo_,hi,100*ag[q].mean(),q.sum(),np.median(D[q])))
