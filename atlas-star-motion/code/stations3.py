"""Every telescope against orbits from Gaia alone, all fetched asteroids, 2014 to December 2026. stations3.py PART OF"""
import sys,gzip,pickle; import fitter; from fitter import *; from collections import defaultdict
fitter.HE=np.load('pert_eph2.npy'); part,of=int(sys.argv[1]),int(sys.argv[2]); WANT=set('T05 T08 M22 W68 R17 F51 F52 G96 703 I41 V00 D29 X05 O18 C40 L76 Z32 W84 M01 K19 N86 G45 P07'.split())
D=gaia_all(); H=np.load('enc.npz'); HM=dict(zip(H['tn'].tolist(),H['H'])); t0=time.time(); S=defaultdict(list); F=sorted(glob.glob('obs/*/*.json.gz'))[part::of]; m=0; bad=0
for f in F:
    n=int(os.path.basename(f)[:-8])
    if n not in D or n not in HM: continue
    L=[q for q in json.load(gzip.open(f,'rt')) if q[9] in WANT and '2015-06'<q[0]<'2026-12-20' and q[9] in CO and q[1] and q[2] and q[8]]
    if len(L)<20: continue
    try:
        z=Test(n,HM[n],D[n])
        for it in range(3):
            z.integrate(PGM0,[]); z.residuals(); w=1/z.s; A=z.h[:,:6]*w[:,None]; sc=np.sqrt((A**2).sum(0)); x=np.linalg.lstsq(A/sc,z.o*w,rcond=1e-14)[0]/sc
            if it<2: z.x+=x[:3]; z.v+=x[3:6]
        G=ground(L,{q[9] for q in L}); a=np.array([x[:8] for x in G]); z.rT,z.rO=a[:,0],a[:,3:6]; z.rU,z.rE,z.rN=unit(a[:,1],a[:,2]); z.integrate(PGM0,[]); u,Dd,P,ph,al=z.look(z.rT,z.rO,(1.,-1.)); d=(z.rU-u-.5*ph)/MAS; ro=np.c_[(d*z.rE).sum(1),(d*z.rN).sum(1)]
    except Exception as e: bad+=1; print(n,repr(e)[:90]); continue
    mg=[q[6] for q in L]
    sn=np.array([g[9] for g in G]); ct=np.array([{'2MASS':0,'Gaia1':1,'Gaia2':2,'Gaia3':3,'Gaia3E':3}.get(q[8],9) for q in L],float); M=np.c_[np.full(len(G),n),a[:,0],ro,a[:,6],np.full(len(G),z.gm),a[:,1:3],ct,[float(q[6] or 0) for q in L]]
    for k in np.unique(sn): S[str(k)].append(M[sn==k])
    assert len(G)==len(L)
    m+=1
    if m%100==0: print(m,'%.0f s'%(time.time()-t0),flush=True)
pickle.dump({k:np.concatenate(v) for k,v in S.items()},open(f'st3_{part}.pkl','wb')); print('done',m,'bad',bad,'%.0f s'%(time.time()-t0))
